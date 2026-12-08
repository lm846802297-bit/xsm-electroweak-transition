from pathlib import Path
import contextlib
import io
import json
import os
import subprocess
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


def python_script(run, source):
    lines = run.splitlines()
    assert lines[0] == "python - <<'PY'" and lines[-1] == "PY"
    return compile("\n".join(lines[1:-1]), source, "exec")


def bridge_script():
    run = workflow("central-ci-pr-dispatch.yml")["jobs"]["dispatch"]["steps"][0]["run"]
    return python_script(run, "central-ci-pr-dispatch")


def push_script():
    steps = workflow("central-ci-dispatch.yml")["jobs"]["dispatch"]["steps"]
    run = next(step["run"] for step in steps if "run" in step)
    return python_script(run, "central-ci-dispatch")


def route_script(name):
    steps = workflow(name)["jobs"]["route"]["steps"]
    run = next(step["run"] for step in steps if step.get("id") == "route")
    return python_script(run, name + "-route")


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
            with patch.object(os, "environ", {**os.environ, **env}), patch.object(urllib.request, "urlopen", fake_urlopen), contextlib.redirect_stdout(io.StringIO()):
                try:
                    exec(bridge_script(), {})
                except SystemExit as exc:
                    return exc.code, calls
        return None, calls

    def execute_route(self, workflow_name, event, *, head_repo=REPO, manifest=False, merge_diff=False):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            output = root / "github_output"
            if manifest:
                (root / ".central-ci.json").write_text("{}", encoding="utf-8")
            head_sha = ""
            merge_sha = ""
            if event == "pull_request" and head_repo == REPO:
                def git(*args):
                    return subprocess.check_output(
                        ["git", "-c", "user.name=CI Test", "-c", "user.email=ci@example.invalid",
                         "-c", "commit.gpgsign=false", *args],
                        cwd=root, text=True, stderr=subprocess.STDOUT,
                    ).strip()

                git("init", "-q")
                (root / "source.txt").write_text("head\n", encoding="utf-8")
                git("add", ".")
                git("commit", "-qm", "source head")
                head_sha = git("rev-parse", "HEAD")
                if not manifest:
                    # A merge with current main may contain a manifest even
                    # though the exact historical PR head does not.
                    (root / ".central-ci.json").write_text("{}", encoding="utf-8")
                elif merge_diff:
                    (root / "base-only.txt").write_text("integrated change\n", encoding="utf-8")
                git("add", ".")
                git("commit", "--allow-empty", "-qm", "simulated merge tree")
                merge_sha = git("rev-parse", "HEAD")
            env = {
                "GITHUB_EVENT_NAME": event,
                "GITHUB_REPOSITORY": REPO,
                "HEAD_REPOSITORY": head_repo,
                "HEAD_SHA": head_sha,
                "GITHUB_SHA": merge_sha,
                "GITHUB_OUTPUT": str(output),
            }
            with contextlib.chdir(root), patch.object(os, "environ", {**os.environ, **env}), contextlib.redirect_stdout(io.StringIO()):
                exec(route_script(workflow_name), {})
            return output.read_text(encoding="utf-8").strip()

    def execute_push(self, *, event="push", ref="refs/heads/research/test", manifest=False, token="test-only", sha=SHA):
        calls = []

        def fake_urlopen(request, timeout):
            calls.append(request)
            return Response()

        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            if manifest:
                (root / ".central-ci.json").write_text("{}", encoding="utf-8")
            env = {"EVENT": event, "SOURCE_REF": ref, "REPOSITORY": REPO, "SHA": sha, "TOKEN": token}
            with contextlib.chdir(root), patch.object(os, "environ", {**os.environ, **env}), patch.object(urllib.request, "urlopen", fake_urlopen), contextlib.redirect_stdout(io.StringIO()):
                try:
                    exec(push_script(), {})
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

    def test_fallback_workflows_keep_fork_and_legacy_triggers(self):
        tests = workflow("tests.yml")
        standards = workflow("standards-adoption-validation.yml")
        self.assertIn("pull_request", tests["on"])
        self.assertIn("workflow_dispatch", tests["on"])
        self.assertIn("research/**", tests["on"]["push"]["branches"])
        self.assertIn("pull_request", standards["on"])
        self.assertIn("workflow_dispatch", standards["on"])
        self.assertNotIn("push", standards["on"])
        for document, job in ((tests, "unit-tests"), (standards, "validate")):
            checkout = document["jobs"]["route"]["steps"][0]
            self.assertIn("github.event.pull_request.head.repo.full_name == github.repository", checkout["if"])
            self.assertNotIn("ref", checkout["with"])
            self.assertEqual(checkout["with"]["fetch-depth"], "2")
            self.assertEqual(document["jobs"][job]["needs"], "route")
            self.assertIn("needs.route.outputs.required == 'true'", document["jobs"][job]["if"])
            self.assertTrue(document["jobs"][job]["steps"][0]["uses"].startswith("actions/checkout@"))
            self.assertNotIn("with", document["jobs"][job]["steps"][0])

    def test_fallback_decisions_for_pr_push_and_manual_events(self):
        cases = [
            ("pull_request", REPO, True, False, "required=false"),
            ("pull_request", REPO, True, True, "required=true"),
            ("pull_request", REPO, False, False, "required=true"),
            ("pull_request", "someone/xsm-fork", True, False, "required=true"),
            ("pull_request", "someone/xsm-fork", False, False, "required=true"),
            ("pull_request", "", False, False, "required=true"),
            ("push", "", True, False, "required=false"),
            ("push", "", False, False, "required=true"),
            ("workflow_dispatch", "", True, False, "required=true"),
        ]
        for workflow_name in ("tests.yml", "standards-adoption-validation.yml"):
            for event, head_repo, manifest, merge_diff, expected in cases:
                with self.subTest(workflow=workflow_name, event=event, head_repo=head_repo, manifest=manifest, merge_diff=merge_diff):
                    self.assertEqual(self.execute_route(workflow_name, event, head_repo=head_repo, manifest=manifest, merge_diff=merge_diff), expected)

    def test_pre_manifest_research_push_stays_local(self):
        result, calls = self.execute_push(manifest=False, token="")
        self.assertEqual(result, 0)
        self.assertEqual(calls, [])

    def test_research_push_checks_exact_source_before_routing(self):
        checkout = workflow("central-ci-dispatch.yml")["jobs"]["dispatch"]["steps"][0]
        self.assertTrue(checkout["uses"].startswith("actions/checkout@"))
        self.assertIn("github.event_name == 'push'", checkout["if"])
        self.assertIn("refs/heads/research/", checkout["if"])
        self.assertIn("github.sha", checkout["with"]["ref"])

    def test_manifest_research_push_dispatches_exact_sha(self):
        result, calls = self.execute_push(manifest=True)
        self.assertIsNone(result)
        self.assertEqual(len(calls), 1)
        self.assertEqual(json.loads(calls[0].data)["client_payload"]["sha"], SHA)

    def test_manifest_research_push_requires_a_token(self):
        result, calls = self.execute_push(manifest=True, token="")
        self.assertEqual(result, "CENTRAL_CI_DISPATCH_TOKEN is missing")
        self.assertEqual(calls, [])

    def test_main_and_manual_dispatch_do_not_silently_skip_missing_manifest(self):
        for event, ref in (("push", "refs/heads/main"), ("workflow_dispatch", "refs/heads/main")):
            with self.subTest(event=event):
                result, calls = self.execute_push(event=event, ref=ref)
                self.assertIsNone(result)
                self.assertEqual(len(calls), 1)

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
