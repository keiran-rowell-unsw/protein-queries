"""Passenger WSGI contract: validate and queue; never calculate on the OOD host."""

import json
import re
import subprocess
from http.server import ThreadingHTTPServer
from io import BytesIO
from pathlib import Path
from threading import Thread
from types import SimpleNamespace
from urllib.parse import urlencode
from urllib.request import urlopen

import ood_app
import pytest


def request(method, path, *, body=b"", cookie="", prefix="/pun/dev/protein-queries",
            remote_user=None):
    captured = {}

    def start(status, headers):
        captured["status"] = status
        captured["headers"] = dict(headers)

    environ = {
        "REQUEST_METHOD": method,
        "PATH_INFO": path,
        "SCRIPT_NAME": prefix,
        "CONTENT_LENGTH": str(len(body)),
        "CONTENT_TYPE": "application/x-www-form-urlencoded",
        "HTTP_COOKIE": cookie,
        "wsgi.input": BytesIO(body),
    }
    if remote_user is not None:
        environ["REMOTE_USER"] = remote_user
    captured["body"] = b"".join(ood_app.application(environ, start))
    return captured


def form_cookie():
    response = request("GET", "/")
    cookie = response["headers"]["Set-Cookie"]
    return response, cookie, cookie.split(";", 1)[0].split("=", 1)[1]


def test_manifest_wsgi_and_form_describe_queued_reports():
    assert "role: passenger" in Path("manifest.yml").read_text()
    from passenger_wsgi import application

    assert application is ood_app.application
    form, cookie, csrf = form_cookie()
    assert cookie and form["status"] == "200 OK"
    assert b"takes precedence over a pasted sequence" in form["body"]
    assert b"Queues a full report job" in form["body"]
    assert b"maximum 5,000 residues" in form["body"]
    assert b"Queue full report" in form["body"]
    assert b' name="email"' not in form["body"]  # recipient derives from REMOTE_USER
    assert b"Immediate preliminary summary" not in form["body"]  # summary removed
    assert b"protein-prop-summary" not in form["body"]  # endpoint removed with the summary
    assert b"lookup.js" in form["body"]
    policy = form["headers"]["Content-Security-Policy"]
    assert "connect-src 'self' https://rest.uniprot.org" in policy
    assert "script-src 'self'" in policy
    # The hidden field must carry the cookie token and the action must be well formed;
    # a mismatch here silently breaks every browser submission (regression guard).
    hidden = re.search(
        rb'name="csrf" id="csrf" value="([0-9a-f]{32})"', form["body"]
    )
    assert hidden and hidden.group(1).decode() == csrf
    action = re.search(rb'action="([^"]*)/run"', form["body"])
    assert action and action.group(1).decode() == "/pun/dev/protein-queries"
    assert b'data-prefix="/pun/dev/protein-queries"' in form["body"]


def test_browser_lookup_asset_is_served_and_traversal_blocked():
    served = request("GET", "/lookup.js")
    assert served["status"] == "200 OK"
    assert served["headers"]["Content-Type"].startswith("application/javascript")
    assert b"rest.uniprot.org" in served["body"]
    assert request("GET", "/missing.js")["status"] == "404 Not Found"
    assert request("GET", "/../input.fasta")["status"] == "404 Not Found"


@pytest.mark.parametrize(
    ("sequence", "accession"),
    [
        (">submitted\nACDEFGHIKLMNPQRSTVWY", ""),
        ("", "Q12345"),
        ("ACDEFGHIKLMNPQRSTVWY", "Q12345"),
    ],
)
def test_every_submission_queues_without_local_report(
    monkeypatch, tmp_path, sequence, accession
):
    monkeypatch.setattr(ood_app, "ROOT", tmp_path)
    monkeypatch.setattr(ood_app, "PBS_STATUS_COMMAND", "/definitely/missing/qstat")
    observed = {}

    def fake_submit(folder, home_url=""):
        observed["folder"] = folder
        observed["home_url"] = home_url
        observed["sequence"] = (folder / "input.fasta").read_text()
        observed["request"] = json.loads((folder / "request.json").read_text())
        assert not (folder / "report.html").exists()
        (folder / "job.json").write_text('{"status":"queued","job_id":"123.server"}')
        return {"status": "queued", "job_id": "123.server"}

    monkeypatch.setattr(ood_app, "submit_report_job", fake_submit)
    _form, cookie, csrf = form_cookie()
    response = request(
        "POST", "/run",
        body=urlencode({"csrf": csrf, "sequence": sequence, "accession": accession}).encode(),
        cookie=cookie,
    )
    assert response["status"] == "303 See Other"
    assert observed["sequence"] == sequence
    assert observed["request"] == {"accession": accession}
    assert observed["home_url"] == "/pun/dev/protein-queries/"
    pending = request(
        "GET", response["headers"]["Location"].removeprefix("/pun/dev/protein-queries")
    )
    assert pending["status"] == "200 OK"
    assert b"Report queued" in pending["body"]
    assert b"123.server" in pending["body"]
    assert b"OOD Active Jobs" in pending["body"]
    assert b"/pun/sys/dashboard/activejobs" in pending["body"]
    assert b"OOD Active Jobs" in pending["body"]
    assert b"<style>" in pending["body"]


def test_reconcile_pbs_status_marks_disappeared_job_unavailable(monkeypatch, tmp_path):
    folder = tmp_path / "report"
    folder.mkdir()
    job = {"status": "running", "job_id": "123.server"}
    monkeypatch.setattr(ood_app, "PBS_STATUS_COMMAND", "/usr/bin/qstat")
    monkeypatch.setattr(ood_app.Path, "is_file", lambda self: str(self) == "/usr/bin/qstat")
    monkeypatch.setattr(ood_app.os, "access", lambda *_args: True)
    monkeypatch.setattr(
        ood_app.subprocess, "run",
        lambda *_args, **_kwargs: SimpleNamespace(returncode=153, stdout=""),
    )
    result = ood_app.reconcile_pbs_status(folder, job)
    assert result["status"] == "unavailable"
    assert "no longer reports" in result["reason"]


def test_reconcile_pbs_status_maps_scheduler_state(monkeypatch, tmp_path):
    folder = tmp_path / "report"
    folder.mkdir()
    monkeypatch.setattr(ood_app, "PBS_STATUS_COMMAND", "/usr/bin/qstat")
    monkeypatch.setattr(ood_app.Path, "is_file", lambda _self: True)
    monkeypatch.setattr(ood_app.os, "access", lambda *_args: True)
    monkeypatch.setattr(
        ood_app.subprocess, "run",
        lambda *_args, **_kwargs: SimpleNamespace(returncode=0, stdout="job_state = R\n"),
    )
    result = ood_app.reconcile_pbs_status(folder, {"status": "queued", "job_id": "123.server"})
    assert result["status"] == "running"


def test_submission_rejects_free_text_email_and_uses_remote_user(monkeypatch, tmp_path):
    monkeypatch.setattr(ood_app, "ROOT", tmp_path)
    monkeypatch.setattr(
        ood_app, "submit_report_job", lambda _folder, home_url="": {"status": "queued"}
    )
    _form, cookie, csrf = form_cookie()
    free_text = request(
        "POST", "/run",
        body=urlencode({
            "csrf": csrf, "sequence": "ACDEFGHIKLMNPQRSTVWY",
            "email": "attacker@example.com",
        }).encode(),
        cookie=cookie,
    )
    assert free_text["status"] == "400 Bad Request"
    for remote, expected in (
        ("z3374843", "z3374843@unsw.edu.au"),
        ("z3374843@katana3", "z3374843@unsw.edu.au"),
    ):
        response = request(
            "POST", "/run",
            body=urlencode({"csrf": csrf, "sequence": "ACDEFGHIKLMNPQRSTVWY"}).encode(),
            cookie=cookie, remote_user=remote,
        )
        assert response["status"] == "303 See Other"
        token = response["headers"]["Location"].rstrip("/").rsplit("/", 2)[-2]
        folder = tmp_path / token
        assert json.loads((folder / "request.json").read_text()) == {
            "accession": "", "email": expected,
        }
    anonymous = request(
        "POST", "/run",
        body=urlencode({"csrf": csrf, "sequence": "ACDEFGHIKLMNPQRSTVWY"}).encode(),
        cookie=cookie,
    )
    assert anonymous["status"] == "303 See Other"
    token = anonymous["headers"]["Location"].rstrip("/").rsplit("/", 2)[-2]
    assert json.loads((tmp_path / token / "request.json").read_text()) == {"accession": ""}
    hostile = request(
        "POST", "/run",
        body=urlencode({"csrf": csrf, "sequence": "ACDEFGHIKLMNPQRSTVWY"}).encode(),
        cookie=cookie, remote_user="bad user;address",
    )
    assert hostile["status"] == "303 See Other"
    token = hostile["headers"]["Location"].rstrip("/").rsplit("/", 2)[-2]
    assert json.loads((tmp_path / token / "request.json").read_text()) == {"accession": ""}


def test_submission_failure_removes_partial_request(monkeypatch, tmp_path):
    monkeypatch.setattr(ood_app, "ROOT", tmp_path)
    monkeypatch.setattr(
        ood_app, "submit_report_job",
        lambda _folder, home_url="": (_ for _ in ()).throw(RuntimeError("qsub unavailable")),
    )
    _form, cookie, csrf = form_cookie()
    response = request(
        "POST", "/run",
        body=urlencode({"csrf": csrf, "sequence": "ACDEFGHIKLMNPQRSTVWY"}).encode(),
        cookie=cookie,
    )
    assert response["status"] == "503 Service Unavailable"
    assert b"could not be queued" in response["body"]
    assert list(tmp_path.iterdir()) == []


def test_csrf_invalid_fasta_and_residue_limit_are_rejected(monkeypatch, tmp_path):
    monkeypatch.setattr(ood_app, "ROOT", tmp_path)
    assert request("POST", "/run", body=b"sequence=ACDE")["status"] == "403 Forbidden"
    _form, cookie, csrf = form_cookie()
    for sequence in (">a\nACD\n>b\nEFG", "A" * 5001):
        response = request(
            "POST", "/run",
            body=urlencode({"csrf": csrf, "sequence": sequence}).encode(),
            cookie=cookie,
        )
        assert response["status"] == "400 Bad Request"
    malformed_accession = request(
        "POST", "/run",
        body=urlencode({"csrf": csrf, "accession": "A123456"}).encode(),
        cookie=cookie,
    )
    assert malformed_accession["status"] == "400 Bad Request"
    assert list(tmp_path.iterdir()) == []
    ood_app.validate_sequence(">synthetic\n" + "A" * 2500 + "\n" + "A" * 2500)


def test_report_email_is_optional_and_added_to_pbs_job(monkeypatch, tmp_path):
    folder = tmp_path / "report"
    folder.mkdir()
    (folder / "input.fasta").write_text("ACDEFGHIKLMNPQRSTVWY")
    monkeypatch.setattr(ood_app, "EXTENDED_PYTHON", "/compute/project/.venv/bin/python")
    monkeypatch.setattr(ood_app, "REPORT_EMAIL", "requestor@unsw.edu.au")
    monkeypatch.setattr(
        ood_app.subprocess, "run",
        lambda *_a, **_kw: SimpleNamespace(returncode=0, stdout="123.server\n"),
    )
    ood_app.submit_report_job(folder)
    script = (folder / ".report.pbs").read_text()
    assert "--recipient requestor@unsw.edu.au" in script
    assert "-m abe" in script


def test_derived_recipient_reaches_the_pbs_job(monkeypatch, tmp_path):
    folder = tmp_path / "report"
    folder.mkdir()
    (folder / "input.fasta").write_text("ACDEFGHIKLMNPQRSTVWY")
    (folder / "request.json").write_text(json.dumps({"email": "z3374843@unsw.edu.au"}))
    monkeypatch.setattr(ood_app, "EXTENDED_PYTHON", "/compute/project/.venv/bin/python")
    seen = {}

    def fake_run(args, **kwargs):
        seen["args"] = args
        return SimpleNamespace(returncode=0, stdout="123.server\n")

    monkeypatch.setattr(ood_app.subprocess, "run", fake_run)
    ood_app.submit_report_job(folder)
    assert seen["args"][seen["args"].index("-M") + 1] == "z3374843@unsw.edu.au"
    script = (folder / ".report.pbs").read_text()
    assert "--recipient z3374843@unsw.edu.au" in script


def test_scheduler_requests_are_admin_configurable(monkeypatch, tmp_path):
    folder = tmp_path / "report"
    folder.mkdir()
    (folder / "input.fasta").write_text("ACDEFGHIKLMNPQRSTVWY")
    monkeypatch.setattr(ood_app, "EXTENDED_PYTHON", "/compute/project/.venv/bin/python")
    monkeypatch.setattr(ood_app, "PBS_WALLTIME", "00:05:00")
    monkeypatch.setattr(ood_app, "PBS_MEMORY", "1gb")
    monkeypatch.setattr(ood_app, "PBS_QUEUE", "serial")
    monkeypatch.setattr(
        ood_app.subprocess, "run",
        lambda *_a, **_kw: SimpleNamespace(returncode=0, stdout="123.server\n"),
    )
    ood_app.submit_report_job(folder)
    script = (folder / ".report.pbs").read_text()
    assert "#PBS -l walltime=00:05:00" in script
    assert "#PBS -l mem=1gb" in script
    assert "#PBS -q serial" in script


def test_reconcile_recovers_the_job_id_from_the_id_file(monkeypatch, tmp_path):
    """A job killed inside the running-write must still reconcile via job-id.txt."""
    folder = tmp_path / "t"
    folder.mkdir()
    (folder / "job-id.txt").write_text("123.server\n")
    monkeypatch.setattr(ood_app, "PBS_STATUS_COMMAND", "/opt/pbs/bin/qstat")
    seen = {}

    def fake_run(args, **kwargs):
        seen["args"] = args
        return SimpleNamespace(returncode=0, stdout="job_state = F\n")

    monkeypatch.setattr(ood_app.subprocess, "run", fake_run)
    result = ood_app.reconcile_pbs_status(folder, {"status": "running"})
    assert seen["args"] == ["/opt/pbs/bin/qstat", "-f", "123.server"]
    assert result["status"] == "unavailable"
    assert json.loads((folder / "job.json").read_text())["status"] == "unavailable"
    (folder / "report.html").write_text("<html></html>")
    finished = ood_app.reconcile_pbs_status(folder, {"status": "running"})
    assert finished["status"] == "complete"


def test_qsub_timeout_salvages_the_job_id_and_keeps_state(monkeypatch, tmp_path):
    folder = tmp_path / "report"
    folder.mkdir()
    (folder / "input.fasta").write_text("ACDEFGHIKLMNPQRSTVWY")
    monkeypatch.setattr(ood_app, "EXTENDED_PYTHON", "/compute/project/.venv/bin/python")

    def fake_run(*_a, **_kw):
        raise subprocess.TimeoutExpired(cmd="qsub", timeout=15, output=b"999.server\n")

    monkeypatch.setattr(ood_app.subprocess, "run", fake_run)
    payload = ood_app.submit_report_job(folder)
    assert payload["status"] == "queued" and payload["job_id"] == "999.server"
    assert (folder / "job-id.txt").read_text().strip() == "999.server"
    assert folder.is_dir()  # never deleted on an unknown submission outcome


def test_qsub_timeout_without_output_records_unknown(monkeypatch, tmp_path):
    folder = tmp_path / "report"
    folder.mkdir()
    (folder / "input.fasta").write_text("ACDEFGHIKLMNPQRSTVWY")
    monkeypatch.setattr(ood_app, "EXTENDED_PYTHON", "/compute/project/.venv/bin/python")
    monkeypatch.setattr(ood_app, "PBS_STATUS_COMMAND", "/definitely/missing/qstat")

    def fake_run(*_a, **_kw):
        raise subprocess.TimeoutExpired(cmd="qsub", timeout=15)

    monkeypatch.setattr(ood_app.subprocess, "run", fake_run)
    payload = ood_app.submit_report_job(folder)
    assert payload["status"] == "unknown"
    job = json.loads((folder / "job.json").read_text())
    assert job["status"] == "unknown" and "timed out" in job["reason"]
    assert folder.is_dir() and not list(folder.glob(".submission-reserved"))
    page = ood_app.pending_page("/pun/dev/protein-queries", "a" * 32, folder)
    assert "Submission outcome unknown" in page
    assert "http-equiv='refresh'" in page and "Submit a new report" in page
    assert "Open report when ready" in page


def _submission_folder(tmp_path):
    folder = tmp_path / "report"
    folder.mkdir()
    (folder / "input.fasta").write_text(">x\nACDEFGHIKLMNPQRSTVWY")
    (folder / "request.json").write_text(json.dumps({"accession": ""}))
    return folder


def test_home_url_reaches_the_real_pbs_script(monkeypatch, tmp_path):
    """The real submission path must accept the documented mount prefix.

    This calls submit_report_job itself, mocking only subprocess.run: the home-URL
    validation lives inside it, so a stubbed submit_report_job would never execute it.
    '/pun/sys/protein-queries/' is the documented deployment prefix; the earlier regex
    rejected every internal slash, which would have 503'd every submission there.
    """
    folder = _submission_folder(tmp_path)
    monkeypatch.setattr(ood_app, "PBS_SUBMIT_COMMAND", "qsub")
    monkeypatch.setattr(ood_app, "EXTENDED_PYTHON", "/compute/project/.venv/bin/python")
    monkeypatch.setattr(
        ood_app.subprocess, "run",
        lambda *_args, **_kwargs: SimpleNamespace(returncode=0, stdout="123.server\n"),
    )
    result = ood_app.submit_report_job(folder, home_url="/pun/sys/protein-queries/")
    assert result == {"status": "queued", "job_id": "123.server"}
    script = (folder / ".report.pbs").read_text()
    assert "--home-url /pun/sys/protein-queries/" in script


@pytest.mark.parametrize("bad", [
    "../../",
    "results/",
    "https://evil.example/",
    "//double-slash",
    "/traversal/../etc",
    "/back\\slash",
    "/space path",
    "/control\x1fchar",
])
def test_home_url_validation_rejects_non_site_paths(monkeypatch, tmp_path, bad):
    """An invalid configured URL must fail before any job artefact is written."""
    folder = _submission_folder(tmp_path)
    monkeypatch.setattr(ood_app, "PBS_SUBMIT_COMMAND", "qsub")
    monkeypatch.setattr(ood_app, "EXTENDED_PYTHON", "/compute/project/.venv/bin/python")
    monkeypatch.setattr(
        ood_app.subprocess, "run", lambda *_args, **_kwargs: pytest.fail("qsub must not run")
    )
    with pytest.raises(RuntimeError, match="home URL"):
        ood_app.submit_report_job(folder, home_url=bad)
    assert not (folder / ".report.pbs").exists()
    assert not (folder / ".submission-reserved").exists()


@pytest.mark.parametrize("percent", ["/a%zzb", "/a%zb", "/a%2", "/a%2Fb", "/a%2eb"])
def test_home_url_validation_requires_well_formed_percent_escapes(percent):
    """A lone '%' must not be legal just because it sits in an otherwise permissive class.

    '%-' inside a character class is parsed as the RANGE %..-, which silently admits '%' as a
    literal and lets a malformed escape through; '%' is therefore kept out of the class and
    every '%' in the path must form a complete %XX. Encoded separators and dots are rejected
    outright: the value comes from SCRIPT_NAME, so '%2F' must never be re-read as '/'.
    """
    assert ood_app.valid_home_url(percent) is False


@pytest.mark.parametrize("mount", [
    "/",
    "/pun/sys/protein-queries/",
    "/pun/dev/protein-queries/",
    "/dev/protein-queries",
    "/pun/sys/dash_board/",
])
def test_home_url_validation_accepts_real_ood_mount_prefixes(mount):
    """Every documented deployment shape must survive validation.

    The app is served under /sys, /dev, and the local root alike, and the earlier regexes
    rejected every path containing an internal slash -- which is all of these but the root --
    turning submission into a deleted folder plus a 503.
    """
    assert ood_app.valid_home_url(mount) is True


def test_submit_report_job_writes_one_full_pbs_job(monkeypatch, tmp_path):
    folder = tmp_path / "report"
    folder.mkdir()
    (folder / "input.fasta").write_text(">x\nACDEFGHIKLMNPQRSTVWY")
    (folder / "request.json").write_text(json.dumps({"accession": "Q12345"}))
    seen = {}

    def fake_run(args, **kwargs):
        seen.update(args=args, kwargs=kwargs)
        return SimpleNamespace(returncode=0, stdout="123.server\n")

    monkeypatch.setattr(ood_app, "EXTENDED_PYTHON", "/compute/project/.venv/bin/python")
    monkeypatch.setattr(ood_app.subprocess, "run", fake_run)
    result = ood_app.submit_report_job(folder)
    assert result == {"status": "queued", "job_id": "123.server"}
    assert seen["args"] == [
        ood_app.PBS_SUBMIT_COMMAND,
        "-o", str(folder / "job.log"),
        "-j", "oe",
        str(folder / ".report.pbs"),
    ]
    assert seen["kwargs"]["timeout"] == 15 and seen["kwargs"]["check"] is False
    assert (folder / "job-id.txt").read_text().strip() == "123.server"
    script = (folder / ".report.pbs").read_text()
    assert "#PBS -N protein-report" in script
    assert "--foldseek" in script and "--accession Q12345" in script
    assert "--lightweight" not in script and "ssh" not in script
    assert "#PBS -l ncpus=1" in script and "#PBS -l mem=2gb" in script
    assert "#PBS -l walltime=00:10:00" in script
    assert '{"status":"running","job_id":"%s"}' in script
    assert "${PBS_JOBID:-}" in script
    assert "#PBS -m abe" in script


def test_default_compute_environment_and_missing_environment(monkeypatch, tmp_path):
    folder = tmp_path / "report"
    folder.mkdir()
    (folder / "input.fasta").write_text("ACDEFGHIKLMNPQRSTVWY")
    python = tmp_path / ".compute-venv" / "bin" / "python"
    monkeypatch.setattr(ood_app, "EXTENDED_PYTHON", "")
    monkeypatch.setattr(ood_app, "DEFAULT_COMPUTE_PYTHON", str(python))
    monkeypatch.setattr(
        ood_app.subprocess, "run", lambda *_a, **_kw: pytest.fail("qsub must not run")
    )
    with pytest.raises(RuntimeError, match="bin/setup-compute-env"):
        ood_app.submit_report_job(folder)
    assert not (folder / ".report.pbs").exists()


def test_compute_setup_is_locked_and_separate_from_passenger():
    script = Path("bin/setup-compute-env").read_text()
    assert "UV_PROJECT_ENVIRONMENT=" in script
    assert "sync --locked --no-dev" in script
    assert "import metapredict" in script and "import torch" in script
    assert ".compute-venv/" in Path(".gitignore").read_text()


def test_pending_failure_escapes_reason_and_completed_report_is_served(monkeypatch, tmp_path):
    monkeypatch.setattr(ood_app, "ROOT", tmp_path)
    token = "a" * 32
    folder = tmp_path / token
    folder.mkdir()
    (folder / "job.json").write_text(
        json.dumps({"status": "failed", "reason": "<script>failed</script>"})
    )
    failed = request("GET", f"/results/{token}/report.html")
    assert b"Report unavailable" in failed["body"]
    assert b"<script>" not in failed["body"] and b"&lt;script&gt;" in failed["body"]
    (folder / "report.html").write_text("<html><body>complete</body></html>")
    complete = request("GET", f"/results/{token}/report.html")
    assert complete["status"] == "200 OK" and b"complete" in complete["body"]
    assert b"Retry enrichment" not in complete["body"]


def test_health_is_read_only_and_reports_pbs_only(monkeypatch):
    monkeypatch.setattr(
        ood_app.subprocess, "run", lambda *_a, **_kw: pytest.fail("health must not run tools")
    )
    response = request("GET", "/health")
    payload = json.loads(response["body"])
    assert payload["report_execution"] == "pbs_only"
    assert payload["pbs_submit_command_exists"] is True
    assert payload["active_jobs_url"] == "/pun/sys/dashboard/activejobs"
    assert payload["uniprot"] == "deferred_to_compute_job"


def test_every_report_figure_is_allowed_and_path_traversal_is_blocked():
    report_source = Path("src/protein_agent/report.py").read_text()
    sections_source = Path("src/protein_agent/report_sections.py").read_text()
    served = set(re.findall(r'(?:src|href)="([a-z]+\.png)"', report_source + sections_source))
    assert served and served <= set(ood_app.FILES)
    traversal = request("GET", "/results/" + "a" * 32 + "/../../input.fasta")
    assert traversal["status"] == "404 Not Found"


def test_local_prototype_serves_every_report_figure(tmp_path):
    from protein_agent.web import make_handler

    source = Path("src/protein_agent/report.py").read_text()
    source += Path("src/protein_agent/report_sections.py").read_text()
    served = set(re.findall(r'(?:src|href)="([a-z]+\.png)"', source))
    token = "c" * 32
    folder = tmp_path / token
    folder.mkdir()
    for name in served:
        (folder / name).write_bytes(b"\x89PNG\r\n\x1a\n" + b"0" * 200)
    with ThreadingHTTPServer(("127.0.0.1", 0), make_handler(tmp_path)) as server:
        thread = Thread(target=server.serve_forever, daemon=True)
        thread.start()
        try:
            for name in sorted(served):
                url = f"http://127.0.0.1:{server.server_port}/results/{token}/{name}"
                with urlopen(url) as response:
                    assert response.status == 200
        finally:
            server.shutdown()
            thread.join()
