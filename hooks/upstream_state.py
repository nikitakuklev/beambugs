"""MkDocs hook: render [[gh:<issue, PR or commit URL>]] as an icon and a link.

States are fetched at build time, so the site shows whether a linked issue or
pull request is open, closed or merged without the exporter tracking it. Uses
GITHUB_TOKEN when set; unauthenticated requests are limited to 60 per hour.
Any API failure stops the build; set BEAMBUGS_OFFLINE=1 to render plain links
without states (local previews only). A commit (`/commit/<40-hex sha>`) has no
state: it renders as a commit icon and its short sha, with no API request, also
offline.

A flag after the URL selects a small marker after the link: `[[gh:<URL> filed]]` for an
issue or PR filed from beambugs evidence, `[[gh:<URL> from_beambugs]]` for an issue, PR
or commit that others made from it. Each marker has its own switch in mkdocs.yml
(`extra: mark_filed` and `extra: mark_from_beambugs`, both required).
"""

from __future__ import annotations

import json
import os
import re
import urllib.error
import urllib.request

PLACEHOLDER = re.compile(
    r"\[\[gh:(https://github\.com/([\w.-]+/[\w.-]+)/"
    r"(?:(?:issues|pull)/(\d+)|commit/([0-9a-f]{40}))[^\]\s]*)"
    r"(?: (filed|from_beambugs))?\]\]"
)
# (icon shortcode, css class, tooltip) per GitHub state; a commit has none, so one icon.
ICONS = {
    "issue-open": ("octicons-issue-opened-16", "bb-open", "Open issue"),
    "issue-completed": ("octicons-issue-closed-16", "bb-done", "Closed issue (completed)"),
    "issue-not_planned": ("octicons-skip-16", "bb-dropped", "Closed issue (not planned)"),
    "issue-duplicate": ("octicons-skip-16", "bb-dropped", "Closed issue (duplicate)"),
    "issue-closed": ("octicons-issue-closed-16", "bb-done", "Closed issue"),
    "pull-open": ("octicons-git-pull-request-16", "bb-open", "Open pull request"),
    "pull-draft": ("octicons-git-pull-request-draft-16", "bb-dropped", "Draft pull request"),
    "pull-merged": ("octicons-git-merge-16", "bb-done", "Merged pull request"),
    "pull-closed": ("octicons-git-pull-request-closed-16", "bb-closed", "Closed pull request"),
    "commit": ("octicons-git-commit-16", "bb-commit", "Commit"),
}
_cache: dict[tuple[str, int], str] = {}
# (mkdocs.yml extra switch, marker after the link) per placeholder flag; two icons of
# one family, so the markers read as related and stay distinct.
MARKS = {
    "filed": (
        "mark_filed",
        ' :material-alpha-b-circle-outline:{ .bb-filed title="Filed from beambugs evidence" }',
    ),
    "from_beambugs": (
        "mark_from_beambugs",
        ' :material-alpha-b-box-outline:{ .bb-from-beambugs title="Opened by others from beambugs evidence" }',
    ),
}


def _get(url: str) -> dict:
    request = urllib.request.Request(
        url, headers={"Accept": "application/vnd.github+json"}
    )
    token = os.environ.get("GITHUB_TOKEN")
    if token:
        request.add_header("Authorization", f"Bearer {token}")
    try:
        with urllib.request.urlopen(request, timeout=30) as response:
            return json.load(response)
    except urllib.error.HTTPError as err:
        hint = "" if token else " Set GITHUB_TOKEN (e.g. $(gh auth token))."
        raise RuntimeError(f"GitHub API {err.code} for {url}: {err.reason}.{hint}") from err


def _state(repo: str, number: int) -> str:
    key = (repo, number)
    if key not in _cache:
        issue = _get(f"https://api.github.com/repos/{repo}/issues/{number}")
        if "pull_request" in issue:
            pull = _get(f"https://api.github.com/repos/{repo}/pulls/{number}")
            if pull.get("merged_at"):
                state = "pull-merged"
            elif pull["state"] == "open" and pull.get("draft"):
                state = "pull-draft"
            else:
                state = f"pull-{pull['state']}"
        elif issue["state"] == "open":
            state = "issue-open"
        else:
            state = f"issue-{issue.get('state_reason') or 'closed'}"
        if state not in ICONS:
            raise RuntimeError(f"unexpected GitHub state {state!r} for {repo}#{number}")
        _cache[key] = state
    return _cache[key]


def _render(match: re.Match, marks: dict[str, str]) -> str:
    url, repo, number, sha, flag = match.groups()
    if sha:
        text, state = f"`{sha[:7]}`", "commit"
    else:
        text = f"{repo.split('/')[1]}#{number}"
        offline = os.environ.get("BEAMBUGS_OFFLINE") == "1"
        state = None if offline else _state(repo, int(number))
    link = f"[{text}]({url})" + marks.get(flag, "")
    if state is None:
        return link
    icon, css, tooltip = ICONS[state]
    return f':{icon}:{{ .{css} title="{tooltip}" }} {link}'


def on_page_markdown(markdown: str, config, **kwargs) -> str:
    marks = {}
    for flag, (switch, mark) in MARKS.items():
        on = config["extra"][switch]  # required: mkdocs.yml states the choice
        if not isinstance(on, bool):
            raise TypeError(f"mkdocs.yml extra.{switch} must be true or false, not {on!r}")
        if on:
            marks[flag] = mark
    markdown = PLACEHOLDER.sub(lambda m: _render(m, marks), markdown)
    # A placeholder the pattern does not match would be published as literal text.
    if unmatched := re.search(r"\[\[gh:[^\]]*\]\]", markdown):
        raise ValueError(f"unrecognized upstream link placeholder {unmatched.group()}")
    return markdown
