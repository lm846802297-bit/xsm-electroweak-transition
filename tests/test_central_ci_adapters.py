from pathlib import Path
import contextlib
import io
import json
import os
import tempfile
import unittest
from unittest.mock import patch
import urllib.error
import urllib.request
import yaml

ROOT = Path(__file__).resolve().parents[1]
WORKFLOWS = ROOT / ".github/workflows"
REPO = "lm846802297-bit/xsm-electroweak-transition"
SHA = "a" * 40


def workflow(name):
    return yaml.load((WORKFLOWS / name).read_text(encoding="utf-8"), Loader=yaml.BaseLoader)


def bridge_script():
    run = workflow("central-ci-pr-dispatch.yml")["jobs"]["dispatch"]["steps"][0]["run"]
    lines = run.splitlines()
    assert lines[0] == "python - <<'PY'" and lines[-1] == "PY"
    return compile("\n".join(lines[1:-1]), "central-ci-pr-dispatch", "exec")


class Response:
    def __enter__(self):
        return self

    def __exit__(self, *_):
        return False


class Coverage(unittest.TestCase):
    def execute_bridge(self, *, head_repo=REPO, sha=SHA, token="test-only", failure=None):
        event = {"workflow_run": {"path": ".github/workflows/central-ci-pr-signal.yml", "event": "pull_request", "head_repository": {"full_name": head_repo}, "head_sha": sha}}
        calls = []

        def fake_urlopen(request, timeout):
            calls.append(request)
            if failure and len(calls) == 1:
                raise urllib.error.HTTPError(str(request), failure, "test", {}, None)
            return Response()

        with tempfile.TemporaryDirectory() as directory:
            event_path = Path(directory) / "event.json"
            event_path.write_text(json.dumps(event), encoding="utf-8")
            env = {"GITHUB_EVENT_PATH": str(event_path), "REPOSITORY": REPO, "TOKEN": token}
            with patch.dict(os.environ, env), patch.object(urllib.request, "urlopen", fake_urlopen), contextlib.redirect_stdout(io.StringIO()):
                try:
                    exec(bridge_script(), {})
                except SystemExit as exc:
                    return exc.code, calls
        return None, calls

    def test_pr_and_research_push_coverage(self):
        signal = workflow("central-ci-pr-signal.yml")["on"]["pull_request"]
        push = workflow("central-ci-dispatch.yml")["on"]["push"]
        self.assertNotIn("paths", signal)
        self.assertNotIn("branches", signal)
        self.assertNotIn("paths", push)
        self.assertEqual(push["branches"], ["main", "research/**"])

    def test_existing_local_checks_remain_available(self):
        tests = workflow("tests.yml")
        standards = workflow("standards-adoption-validation.yml")
        self.assertIn("pull_request", tests["on"])
        self.assertIn("research/**", tests["on"]["push"]["branches"])
        self.assertNotIn("if", tests["jobs"]["unit-tests"])
        self.assertIn("pull_request", standards["on"])

    def test_manifest_without_dispatch_token_fails(self):
        result, calls = self.execute_bridge(token="")
        self.assertEqual(result, "CENTRAL_CI_DISPATCH_TOKEN is missing")
        self.assertEqual(len(calls), 1)

    def test_same_repo_manifest_dispatches_exact_head(self):
        result, calls = self.execute_bridge()
        self.assertIsNone(result)
        self.assertEqual(len(calls), 2)
        self.assertEqual(calls[0], f"https://raw.githubusercontent.com/{REPO}/{SHA}/.central-ci.json")
        payload = json.loads(calls[1].data)
        self.assertEqual(payload["client_payload"]["sha"], SHA)
        self.assertEqual(payload["client_payload"]["repository"], REPO)

    def test_pre_manifest_head_skips_without_a_token(self):
        result, calls = self.execute_bridge(token="", failure=404)
        self.assertEqual(result, 0)
        self.assertEqual(len(calls), 1)

    def test_fork_is_skipped_before_network_access(self):
        result, calls = self.execute_bridge(head_repo="someone/xsm-fork")
        self.assertEqual(result, 0)
        self.assertEqual(calls, [])

    def test_non_404_network_error_is_not_treated_as_success(self):
        with self.assertRaises(urllib.error.HTTPError):
            self.execute_bridge(failure=500)

    def test_invalid_sha_is_rejected_before_network_access(self):
        result, calls = self.execute_bridge(sha="abc")
        self.assertIsInstance(result, str)
        self.assertEqual(calls, [])


if __name__ == "__main__":
    unittest.main()
