"""Update denovocall's existing Bioconda recipe or request review of its passing PRs."""
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from urllib.parse import urlencode

from conda.models.version import VersionOrder

OWNER = "duzezhen"
UPSTREAM = "bioconda/bioconda-recipes"
FORK = f"{OWNER}/bioconda-recipes"
FORK_URL = f"https://github.com/{FORK}.git"
RECIPE = Path("recipes/denovocall/meta.yaml")
BASE_VERSION = r"[0-9]+(?:\.[0-9]+)+"
VERSION = BASE_VERSION + r"_r[0-9]+"
REVIEW_BRANCH = re.compile(f"add-denovocall|update-denovocall-{VERSION}")
RELEASES = f"https://github.com/{OWNER}/denovocall/releases"
SOURCE = RELEASES + "/download/v{{ upstream_version }}/denovocall-v{{ upstream_version }}-src.tar.gz"
COMMENT = "@BiocondaBot please add label"


def run(*args):
    return subprocess.check_output(args, text=True).strip()


def api(path):
    return json.loads(run("gh", "api", f"repos/{UPSTREAM}/{path}"))


def pages(path):
    data = json.loads(run("gh", "api", "--paginate", "--slurp", f"repos/{UPSTREAM}/{path}"))
    return [item for page in data for item in page]


def check_owner():
    if run("gh", "api", "user", "--jq", ".login").casefold() != OWNER:
        raise SystemExit(f"BIOCONDA_PR_TOKEN must belong to {OWNER}.")


def single_match(text, pattern):
    matches = list(re.finditer(pattern, text, re.MULTILINE))
    if len(matches) != 1:
        raise ValueError(f"Expected exactly one match for {pattern} in {RECIPE}")
    return matches[0]


def field_span(text, section, key):
    """Locate a direct scalar in a v0 recipe, retaining its quotes, comments and spacing."""
    block = single_match(text, rf"^{section}:[ \t]*(?:#.*)?\n((?:[ \t].*(?:\n|$)|\n)*)")
    match = single_match(block[1], rf"""^  {key}:[ \t]*(["']?)([^#\n]*?)\1[ \t]*(?:#.*)?$""")
    return slice(block.start(1) + match.start(2), block.start(1) + match.end(2))


def update_recipe(text, version, digest, *, existing_pr=False):
    decl = single_match(text, r"""^{%\s*set\s+version\s*=\s*(["'])([^"'\n]+)\1\s*%}[ \t]*$""")
    current = decl[2]
    if not re.fullmatch(VERSION, current):
        raise ValueError(f"Unsupported current recipe version: {current}")
    if existing_pr and current != version:
        raise ValueError(f"Open PR proposes {current}, expected {version}")
    if VersionOrder(version) < VersionOrder(current):
        print(f"Bioconda already carries a newer version ({current}).")
        return None
    # A new digest is valid only with the matching source URL and tag expression.
    single_match(text, r"""^{%\s*set\s+upstream_version\s*=\s*version\s*\|\s*replace\(\s*(["'])_(r?)\1\s*,\s*(["'])-\2\3\s*\)\s*%}[ \t]*$""")
    if text[field_span(text, "package", "version")] != "{{ version }}" or text[field_span(text, "source", "url")] != SOURCE:
        raise ValueError(f"Unexpected package version or source URL in {RECIPE}")
    checksum = field_span(text, "source", "sha256")
    build = field_span(text, "build", "number")
    if not re.fullmatch("[a-f0-9]{64}", text[checksum]) or not text[build].isdigit():
        raise ValueError(f"Unsupported source checksum or build number in {RECIPE}")
    if VersionOrder(current) == VersionOrder(version):
        if current != version or text[checksum] != digest:
            raise ValueError(f"Conflicting tag or archive for Conda version {current}")
        print(f"The {current} recipe already has the release checksum.")
        return None
    edits = [(decl.span(2), version), ((checksum.start, checksum.stop), digest), ((build.start, build.stop), "0")]
    for (start, end), value in sorted(edits, reverse=True):
        text = text[:start] + value + text[end:]
    return text


def propose_update():
    tag, digest = os.environ["RELEASE_TAG"], os.environ["SOURCE_SHA256"]
    if not re.fullmatch("v" + BASE_VERSION + r"-r[0-9]+", tag) or not re.fullmatch("[a-f0-9]{64}", digest):
        raise ValueError("Expected a release tag such as v0.1-r2 and a verified SHA-256")
    version = tag[1:].replace("-", "_")
    if not RECIPE.is_file():
        if RECIPE.parent.exists():
            raise ValueError(f"Found the recipe directory without {RECIPE.name}; inspect its format.")
        print("::notice::Submit the first denovocall recipe manually. Rerun after it merges to process a later release.")
        return
    updated = update_recipe(RECIPE.read_text(), version, digest)
    if updated is None:
        return
    if not os.environ.get("GH_TOKEN"):
        raise SystemExit("Set the BIOCONDA_PR_TOKEN repository secret to propose a Bioconda update.")
    check_owner()

    branch = f"update-denovocall-{version}"
    head = f"{OWNER}:{branch}"
    existing = api("pulls?" + urlencode({"head": head, "base": "master", "state": "all", "per_page": 100}))
    if existing:
        pr = next((p for p in existing if p["state"] == "open"), existing[0])
        if pr["state"] == "open":
            if (pr["head"]["repo"] or {}).get("full_name") != FORK:
                raise ValueError(f"Unexpected head repository on {pr['html_url']}")
            proposed = run("gh", "api", "-H", "Accept: application/vnd.github.raw+json",
                           f"repos/{FORK}/contents/{RECIPE}?ref={pr['head']['sha']}")
            update_recipe(proposed + "\n", version, digest, existing_pr=True)
        print(f"Existing PR ({pr['state']}): {pr['html_url']}")
        return

    run("gh", "auth", "setup-git", "--hostname", "github.com")
    ref = f"refs/heads/{branch}"
    if run("git", "ls-remote", "--heads", FORK_URL, ref):
        # A previous run may have pushed the branch before it could open its PR.
        run("git", "fetch", "--no-tags", FORK_URL, ref)
        tip = run("git", "rev-parse", "FETCH_HEAD")
        files = api(f"compare/master...{tip}")["files"]
        previous = subprocess.check_output(["git", "show", f"{tip}:{RECIPE}"], text=True)
        mode = run("git", "ls-tree", tip, "--", str(RECIPE)).split()[0]
        if ([(f["status"], f["filename"]) for f in files] != [("modified", str(RECIPE))] or
                previous != updated or mode != run("git", "ls-tree", "HEAD", "--", str(RECIPE)).split()[0]):
            raise SystemExit(f"Existing branch {branch} differs from the expected recipe update.")
    else:
        RECIPE.write_text(updated)
        run("git", "add", "--", str(RECIPE))
        run("git", "-c", f"user.name={OWNER}", "-c", f"user.email={OWNER}@users.noreply.github.com",
            "commit", "-m", f"Update denovocall to {version}")
        push = ("git", "push", FORK_URL, f"HEAD:{ref}")
        result = subprocess.run(push, stderr=subprocess.PIPE, text=True, env={**os.environ, "LC_ALL": "C"})
        if result.returncode:
            if "shallow update not allowed" not in result.stderr or run("git", "rev-parse", "--is-shallow-repository") != "true":
                raise SystemExit(result.stderr)
            run("git", "fetch", "--unshallow", "--filter=blob:none", "origin", "master")
            run(*push)
    print(run("gh", "pr", "create", "--repo", UPSTREAM, "--base", "master", "--head", head,
              "--title", f"Update denovocall to {version}", "--body",
              f"Update to [{tag}]({RELEASES}/tag/{tag}) with source SHA-256 `{digest}`."))


def reviewable(pr):
    return (pr["state"] == "open" and not pr["draft"] and pr["base"]["ref"] == "master"
            and pr["user"]["login"] == OWNER and (pr["head"]["repo"] or {}).get("full_name") == FORK
            and REVIEW_BRANCH.fullmatch(pr["head"]["ref"])
            and not any(label["name"] == "please review & merge" for label in pr["labels"]))


def checks_pass(tip):
    revision = f"commits/{tip}"
    checks = api(f"{revision}/check-runs?filter=latest&per_page=100")
    runs = checks["check_runs"]
    if len(runs) != checks["total_count"] or any(
        r["status"] != "completed" or r["conclusion"] not in ("success", "neutral", "skipped") for r in runs
    ):
        return False
    statuses = api(f"{revision}/status?per_page=100")
    if statuses["total_count"] and statuses["state"] != "success":
        return False
    successes = {(r["name"], r["app"]["id"]) for r in runs if r["conclusion"] == "success"}
    names = {n for n, _ in successes} | {s["context"] for s in statuses["statuses"] if s["state"] == "success"}
    # The first completed CI job can show up before other required jobs are registered.
    protection = api("branches/master").get("protection", {}).get("required_status_checks") or {}
    required = {(c["context"], c.get("app_id")) for c in protection.get("checks", [])}
    required.update((name, None) for name in protection.get("contexts", []))
    for rule in api("rules/branches/master"):
        if rule["type"] == "required_status_checks":
            required.update((c["context"], c.get("integration_id")) for c in rule["parameters"]["required_status_checks"])
    return bool(required) and all(n in names and (app in (None, -1) or (n, app) in successes) for n, app in required)


def request_reviews():
    if not os.environ.get("GH_TOKEN"):
        print("::notice::Set BIOCONDA_PR_TOKEN to enable automatic Bioconda review requests.")
        return
    check_owner()
    prs = json.loads(run("gh", "pr", "list", "--repo", UPSTREAM, "--state", "open", "--author", OWNER,
                         "--base", "master", "--limit", "1000", "--json", "number,headRefName"))
    for item in prs:
        if not REVIEW_BRANCH.fullmatch(item["headRefName"]):
            continue
        number = item["number"]
        endpoint = f"pulls/{number}"
        pr = api(endpoint)
        if not reviewable(pr) or not checks_pass(pr["head"]["sha"]):
            continue
        prefix = f"{RECIPE.parent}/"
        files = pages(f"{endpoint}/files?per_page=100")
        if len(files) != pr["changed_files"] or not files or any(
            not f[k].startswith(prefix) for f in files for k in ("filename", "previous_filename") if k in f
        ):
            continue
        comments = pages(f"issues/{number}/comments?per_page=100")
        if any(c["user"]["login"] == OWNER and c["body"].strip().casefold() == COMMENT.casefold() for c in comments):
            continue
        latest = api(endpoint)
        if reviewable(latest) and latest["head"]["sha"] == pr["head"]["sha"]:
            run("gh", "pr", "comment", str(number), "--repo", UPSTREAM, "--body", COMMENT)
            print(f"Requested review of {latest['html_url']}")


if __name__ == "__main__":
    if sys.argv[1:] == ["--request-review"]:
        request_reviews()
    elif not sys.argv[1:]:
        propose_update()
    else:
        raise SystemExit("Usage: update_bioconda.py [--request-review]")
