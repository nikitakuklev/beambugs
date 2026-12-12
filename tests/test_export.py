"""Exercise shared-helper publication from a ledger through generated downloads."""

import json
from collections.abc import Set as AbstractSet
from pathlib import Path

import yaml
from hooks import upstream_state
from tools import export

RUNS = (
    "found:\n  - model: first\n    date: 2026-01-02\n"
    "    code: {{ref: release, commit: {commit}}}\n"
    "confirmed:\n  - model: second\n    date: 2026-01-02\n"
    "    code: {{ref: release, commit: {commit}}}\n"
)
VERIFIED = (
    "verified:\n  date: 2026-01-03\n"
    "  code: {{ref: main, commit: head01}}\n  result: {result}\n"
)


def snapshot(root: Path) -> dict[str, bytes]:
    return {
        str(path.relative_to(root)): path.read_bytes()
        for path in root.rglob("*")
        if path.is_file()
    }


def seed_commits(root: Path, commits: dict[str, dict]) -> None:
    """Cached upstream facts, so the exporter needs no GitHub lookups."""
    (root / "tools").mkdir(exist_ok=True)
    (root / "tools" / "commits.json").write_text(json.dumps(commits))


def commit(committed: str, tip_seen: str | None = None) -> dict:
    return {
        "sha": "0" * 40,
        "committed": committed,
        "tip_seen": tip_seen,
        "superseded": tip_seen is None,
    }


def config(code: str, ledger: Path) -> dict:
    return {
        "name": code,
        "homepage": "https://example.org",
        "repository": f"example/{code}",
        "branch": "main",
        "repositories": {},
        "ledger": str(ledger),
        "areas": {"tracking.md": "Tracking"},
        "modules": [],
        "run": "Run the downloaded script with its helpers.",
    }


def provenance(runs: str, verified: str = "") -> str:
    return f"**Provenance.**\n```yaml\n{runs}{verified}```\n"


def isolate(tmp_path: Path, monkeypatch, published: AbstractSet[str] = frozenset()) -> None:
    """Export into tmp_path, with `published` as the IDs on the public site."""
    monkeypatch.setattr(export, "ROOT", tmp_path)
    monkeypatch.setattr(export, "DOCS", tmp_path / "docs")
    monkeypatch.setattr(export, "published_ids", lambda code: set(published))
    # Tags are read live from GitHub; these ledgers' commits carry none.
    monkeypatch.setattr(export.UpstreamCommits, "release", lambda self, repo, commit: None)


def test_shared_helpers(tmp_path, monkeypatch):
    isolate(tmp_path, monkeypatch)
    seed_commits(
        tmp_path,
        {f"example/{code}": {"abc123": commit("2026-01-01")} for code in ("alpha", "beta")},
    )
    codes = {}
    for code in ("alpha", "beta"):
        ledger = tmp_path / code
        repro = ledger / "repro"
        repro.mkdir(parents=True)
        (ledger / "filed.md").write_text("")
        (repro / "_shared.py").write_text(
            f'"""Shared {code} setup."""\nimport _nested\n'
        )
        (repro / "_nested.py").write_text('"""Transitive helper."""\nimport _shared\n')
        (repro / "_extra.py").write_text('"""An additional helper."""\n')
        (repro / "_unused.py").write_text('"""Unused helper."""\n')
        rows, entries = [], []
        for number in (1, 2):
            entry_id = f"TRK-{number:02}"
            rows.append(
                f"| {entry_id} | P2 | Example | Reproduced, independently rechecked"
                " | Wrong physics | |"
            )
            entries.append(
                f"## {entry_id} — Example\n\n**Summary.** Example summary.\n\n"
                + provenance(RUNS.format(commit="abc123"))
            )
            (repro / f"{entry_id}.py").write_text(
                f'"""{entry_id}: Example\n\nExample summary.\n\nDemonstrate it."""\n'
                "import _shared\n" + ("import _extra\n" if number == 2 else "")
            )
        (ledger / "tracking.md").write_text("\n".join(rows + entries))
        codes[code] = config(code, ledger)
    (tmp_path / "codes.yaml").write_text(yaml.safe_dump(codes))

    export.main(list(codes))
    docs = tmp_path / "docs"
    records = json.loads((docs / "defects.json").read_text())
    assert len(records) == 4
    for record in records:
        code, entry_id = record["code"], record["id"]
        page = docs / record["page"]
        expected = [f"{entry_id}.py", "../helpers/_shared.py", "../helpers/_nested.py"]
        if entry_id == "TRK-02":
            expected.append("../helpers/_extra.py")
        assert set(record["reproducers"]) == set(expected)
        assert not list(page.glob("_*.py"))
        markdown = (page / "index.md").read_text()
        helper_page = (docs / code / "helpers/index.md").read_text()
        for name in expected:
            source = tmp_path / code / "repro" / Path(name).name
            assert (page / name).read_bytes() == source.read_bytes()
            assert f"]({name})" in markdown
            if name.startswith("../"):
                assert f"{{ #{source.stem} }}" in helper_page
                assert source.read_text().splitlines()[0] in helper_page
                assert source.read_text().splitlines()[0] not in markdown
        assert not (docs / code / "helpers/_unused.py").exists()
        assert len(list((docs / code).rglob("_shared.py"))) == 1

    before_check = snapshot(docs)
    export.main(["--check", *codes])
    assert snapshot(docs) == before_check

    # Regeneration must remove helpers no entry imports, preserving the other code.
    script = tmp_path / "alpha/repro/TRK-02.py"
    script.write_text(script.read_text().replace("import _extra\n", ""))
    beta_before = snapshot(docs / "beta")
    export.main(["alpha"])
    assert not (docs / "alpha/helpers/_extra.py").exists()
    assert "_extra.py" not in (docs / "alpha/helpers/index.md").read_text()
    assert snapshot(docs / "beta") == beta_before


def test_source_link_labels():
    """An interval bracket before a permalink stays out of its label, and a label wrapped
    across ledger lines becomes one line, so the Source table row stays intact."""
    url = "https://github.com/o/r/blob/abc/a.py#L1-L2"
    field = f"Selections lie in [0, N). See [`split`,\na.py:1–2]({url})."
    assert export.source_links("X-01", field) == [{"label": "`split`, a.py:1–2", "url": url}]


def test_current_run_gate(tmp_path, monkeypatch):
    """Publication needs a head run or a commit at most CURRENT_DAYS old on the run date."""
    isolate(tmp_path, monkeypatch)
    monkeypatch.setattr(
        export.UpstreamCommits, "release",
        lambda self, repo, commit: "v2.0" if commit == "head01" else None,
    )
    seed_commits(
        tmp_path,
        {
            "example/alpha": {
                "fresh1": commit("2025-12-26"),  # 7 days old on 2026-01-02
                "stale1": commit("2025-12-25"),
                "tip001": commit("2025-12-01", tip_seen="2026-01-05"),
                "head01": commit("2026-01-03"),
            }
        },
    )
    cases = {
        "TRK-01": provenance(RUNS.format(commit="fresh1")),
        "TRK-02": provenance(RUNS.format(commit="stale1")),
        "TRK-03": provenance(RUNS.format(commit="tip001")),
        "TRK-04": provenance(RUNS.format(commit="stale1"), VERIFIED.format(result="reproduced")),
        "TRK-05": provenance(RUNS.format(commit="stale1"), VERIFIED.format(result="not reproduced")),
        # A source-reading session on a fresh commit is not a run; the executed one is stale.
        "TRK-06": provenance(
            "found:\n  - model: first\n    date: 2026-01-02\n    executed: false\n"
            "    code: {ref: release, commit: fresh1}\n"
            "confirmed:\n  - model: second\n    date: 2026-01-02\n"
            "    code: {ref: release, commit: stale1}\n"
        ),
    }
    ledger = tmp_path / "alpha"
    (ledger / "repro").mkdir(parents=True)
    (ledger / "filed.md").write_text("")
    rows, entries = [], []
    for entry_id, block in cases.items():
        rows.append(
            f"| {entry_id} | P2 | Example | Reproduced, independently rechecked | Wrong physics | |"
        )
        entries.append(
            f"## {entry_id} — Example\n\n**Summary.** Example summary.\n\n"
            f"**Justification.** Example.\n\n{block}"
        )
    (ledger / "tracking.md").write_text("\n".join(rows + entries))
    (tmp_path / "codes.yaml").write_text(yaml.safe_dump({"alpha": config("alpha", ledger)}))

    export.main(["alpha"])
    published = json.loads((tmp_path / "docs/defects.json").read_text())
    records = {r["id"]: r["last_reproduced"] for r in published}
    assert set(records) == {"TRK-01", "TRK-03", "TRK-04", "TRK-05"}
    assert records["TRK-01"]["code"]["committed"] == "2025-12-26"
    assert not records["TRK-01"]["head"]
    assert records["TRK-03"]["head"]
    assert records["TRK-04"]["date"] == "2026-01-03" and records["TRK-04"]["head"]
    assert records["TRK-05"]["code"]["commit"] == "stale1"
    assert records["TRK-05"]["head_not_reproduced"]["code"]["commit"] == "head01"
    # A fixed entry keeps its actual reproduction date and exposes the passing head run.
    fixed_page = (tmp_path / "docs/alpha/TRK-05/index.md").read_text()
    assert "| Last reproduced | 2026-01-02" in fixed_page
    assert "| Status | **Fixed upstream**: not reproduced on 2026-01-03" in fixed_page
    assert "release [v2.0](https://github.com/example/alpha/tree/v2.0) (`head01`)" in fixed_page
    present_page = (tmp_path / "docs/alpha/TRK-04/index.md").read_text()
    assert "| Last reproduced | 2026-01-03" in present_page
    assert "| Status |" not in present_page
    index = (tmp_path / "docs/alpha/index.md").read_text()
    assert '[TRK-05](TRK-05/index.md) <span class="bb-fixed">Fixed</span>' in index
    assert index.count('class="bb-fixed"') == 1
    # The home page counts the fixed entry in both columns.
    home = (tmp_path / "docs/index.md").read_text()
    assert "| Code | Entries | Fixed |" in home
    assert "](alpha/index.md) | 4 | 1 |" in home


def test_published_entries_stay(tmp_path, monkeypatch):
    """An entry on the public site may not leave it, unless codes.yaml lists it as merged;
    a filed.md row the parser cannot attribute is an error, not a dropped `filed` link."""
    seed_commits(tmp_path, {"example/alpha": {"abc123": commit("2026-01-01"), "stale1": commit("2025-12-01")}})
    ledger = tmp_path / "alpha"
    (ledger / "repro").mkdir(parents=True)
    filed = ledger / "filed.md"
    rows, entries = [], []
    for entry_id, sha in (("TRK-01", "abc123"), ("TRK-02", "stale1")):
        rows.append(f"| {entry_id} | P2 | Example | Reproduced, independently rechecked | Wrong physics | |")
        entries.append(
            f"## {entry_id} — Example\n\n**Summary.** Example summary.\n\n"
            f"**Justification.** Example.\n\n{provenance(RUNS.format(commit=sha))}"
        )
    (ledger / "tracking.md").write_text("\n".join(rows + entries))
    codes = {"alpha": config("alpha", ledger)}
    (tmp_path / "codes.yaml").write_text(yaml.safe_dump(codes))

    def check(published: set[str]) -> str:
        isolate(tmp_path, monkeypatch, published)
        try:
            export.main(["--check", "alpha"])
        except export.LedgerError as err:
            return str(err)
        return ""

    filed.write_text("| — | example/alpha | https://github.com/example/alpha/issues/1 |\n")
    assert check({"TRK-01"}) == ""
    # TRK-02 fails the current-run gate; TRK-03 is gone from the ledger.
    err = check({"TRK-01", "TRK-02", "TRK-03"})
    assert "TRK-02 (no current run" in err and "TRK-03 (not in the ledger)" in err
    codes["alpha"]["merged"] = {"TRK-02": "TRK-01", "TRK-03": "TRK-01"}
    (tmp_path / "codes.yaml").write_text(yaml.safe_dump(codes))
    assert check({"TRK-01", "TRK-02", "TRK-03"}) == ""
    codes["alpha"]["merged"] = {"TRK-03": "TRK-02"}
    (tmp_path / "codes.yaml").write_text(yaml.safe_dump(codes))
    assert "point to unpublished ['TRK-02']" in check({"TRK-01"})

    filed.write_text("| TRK-01 | example/alpha | https://github.com/example/alpha/issues/1 |\n")
    assert "neither a linked ID nor —" in check(set())


def test_from_beambugs(tmp_path, monkeypatch):
    """`from_beambugs` reaches defects.json and the code table's marker flag only on others'
    reports and fixes; a non-boolean, a discussion item, one of our filings or a misspelled
    key is an error rather than a silently missing marker."""
    isolate(tmp_path, monkeypatch)
    seed_commits(tmp_path, {"example/alpha": {"abc123": commit("2026-01-01")}})
    ledger = tmp_path / "alpha"
    (ledger / "repro").mkdir(parents=True)
    base = "https://github.com/example/alpha"
    ours, report, fix, other = (
        f"{base}/{p}" for p in ("issues/1", "issues/2", "pull/3", "issues/4")
    )
    (ledger / "filed.md").write_text(f"| [TRK-01](tracking.md) | {ours} |\n| — | {other} |\n")
    (tmp_path / "codes.yaml").write_text(yaml.safe_dump({"alpha": config("alpha", ledger)}))

    def write(items: str) -> None:
        (ledger / "tracking.md").write_text(
            "| TRK-01 | P2 | Example | Reproduced, independently rechecked | Wrong physics | |\n"
            "## TRK-01 — Example\n\n**Summary.** Example summary.\n\n**Justification.** Example.\n\n"
            + provenance(RUNS.format(commit="abc123") + "upstream:\n" + items)
        )

    write(
        f"  - {{url: {report}, relation: report, from_beambugs: true}}\n"
        f"  - {{url: {fix}, relation: fix}}\n"
    )
    export.main(["alpha"])
    [record] = json.loads((tmp_path / "docs/defects.json").read_text())
    assert [(u["url"], u["relation"], u["from_beambugs"]) for u in record["upstream"]] == [
        (ours, "filed", False),
        (report, "report", True),
        (fix, "fix", False),
    ]
    index = (tmp_path / "docs/alpha/index.md").read_text()
    assert f"[[gh:{ours} filed]]" in index
    assert f"[[gh:{report} from_beambugs]]" in index
    assert f"[[gh:{fix}]]" in index

    for item, error in (
        (f"{{url: {report}, relation: report, from_beambugs: 'true'}}", "must be true or false"),
        (f"{{url: {report}, relation: discussion, from_beambugs: true}}", "on discussion item"),
        (f"{{url: {ours}, relation: report, from_beambugs: true}}", "lists as our filing"),
        (f"{{url: {other}, relation: fix, from_beambugs: true}}", "lists as our filing"),
        (f"{{url: {report}, relation: report, from_beambug: true}}", "keys outside"),
    ):
        write(f"  - {item}\n")
        try:
            export.main(["--check", "alpha"])
        except export.LedgerError as err:
            assert error in str(err), err
        else:
            raise AssertionError(f"accepted {item}")


def test_commit_items(tmp_path, monkeypatch):
    """A fix committed without a pull request is an upstream item keyed by its full sha: it
    reaches defects.json, the entry page's Commit row and the code table's PR column with its
    marker, and the hook renders it with no GitHub request. The index cell may link it by a
    sha prefix but may not link a commit that is not an item; commit permalinks elsewhere are
    not items. A short sha in the item or a `report` relation is an error."""
    isolate(tmp_path, monkeypatch)
    seed_commits(tmp_path, {"example/alpha": {"abc123": commit("2026-01-01")}})
    ledger = tmp_path / "alpha"
    (ledger / "repro").mkdir(parents=True)
    (ledger / "filed.md").write_text("")
    (tmp_path / "codes.yaml").write_text(yaml.safe_dump({"alpha": config("alpha", ledger)}))
    sha = "cbf3f37437e954f56e606ed283b5c4baaf1729ce"
    base = "https://github.com/example/alpha/commit"
    fix = f"{base}/{sha}"
    head = f"[`0123456`]({base}/0123456789abcdef0123456789abcdef01234567)"

    def write(item: str, cell: str) -> None:
        (ledger / "tracking.md").write_text(
            "| TRK-01 | P2 | Example | Reproduced, independently rechecked | Wrong physics"
            f" | {cell} |\n## TRK-01 — Example\n\n**Summary.** Example summary.\n\n"
            "**Justification.** Example.\n\n"
            + provenance(RUNS.format(commit="abc123") + f"upstream:\n  - {item}\n")
            + f"\n**Current upstream.** Fixed on head {head}.\n"
        )

    cell = f"Fixed by [`{sha[:12]}`]({base}/{sha[:12]})"  # a sha prefix links the item
    write(f"{{url: {fix}, relation: fix, from_beambugs: true}}", cell)
    export.main(["alpha"])
    [record] = json.loads((tmp_path / "docs/defects.json").read_text())
    assert record["upstream"] == [
        {
            "repository": "example/alpha",
            "sha": sha,
            "kind": "commit",
            "url": fix,
            "relation": "fix",
            "from_beambugs": True,
        }
    ]
    page = (tmp_path / "docs/alpha/TRK-01/index.md").read_text()
    assert f"| Commit | [[gh:{fix}]], fix, opened by others from this evidence |" in page
    index = (tmp_path / "docs/alpha/index.md").read_text()
    assert f" |  | [[gh:{fix} from_beambugs]] |\n" in index  # empty Issue column, then PR

    def no_request(url: str) -> dict:
        raise AssertionError(f"GitHub request for a commit: {url}")

    monkeypatch.setattr(upstream_state, "_get", no_request)
    monkeypatch.delenv("BEAMBUGS_OFFLINE", raising=False)
    extra = {"extra": {"mark_filed": True, "mark_from_beambugs": True}}
    assert upstream_state.on_page_markdown(f"[[gh:{fix} from_beambugs]]", extra) == (
        f':octicons-git-commit-16:{{ .bb-commit title="Commit" }} [`cbf3f37`]({fix})'
        + upstream_state.MARKS["from_beambugs"][1]
    )

    for item, cell, error in (
        (f"{{url: {base}/{sha[:12]}, relation: fix}}", "", "full 40-hex sha"),
        (f"{{url: {fix}, relation: report}}", "", "a commit is a fix or a discussion"),
        (f"{{url: {fix}, relation: fix}}", f"Present on {head}", "index links commit"),
    ):
        write(item, cell)
        try:
            export.main(["--check", "alpha"])
        except export.LedgerError as err:
            assert error in str(err), err
        else:
            raise AssertionError(f"accepted {item} with index cell {cell!r}")
