"""Command `report`: the calculation report of solved analyses as an HTML file (see `feab.report`).

The module sits above `feab.app` (the report draws with the viewer's scene), so the application loads it by name through
`feab.app.EXTENSIONS` instead of importing it; every front end that has a `Session` therefore has the command."""
from __future__ import annotations

from pathlib import Path

from feab.app.session import CommandError, Session, command
from feab.report import make_report


def solved_analyses(self: Session) -> list[str]:
    """Names of the analyses of the project whose results are up to date (not a command)."""
    return [a.name for a in self.project_data().analyses if self.state(a.name) == "up_to_date"]


@command
def report(self: Session, analysis: str = "", path: str = "", lang: str = "cs", fields: list[str] | None = None,
           cases: list[str] | None = None, images: bool = True, pdf: bool = False, title: str = "", max_cases: int = 4,
           verification: bool = False, docx: bool = False) -> dict:
    """Write the calculation report to `path` (.html, default: next to the project file or in the working folder): one
    self-contained HTML (pictures embedded) with the model summary (geometry, parts, materials, mesh statistics), the setup
    tables (supports, loads, cases, settings), pictures of the setup (supports blue, loads red) and of the result contours,
    the extreme values per case, reactions and equilibrium, safety factors against Re and Rm, warnings and the check of the
    setup. `analysis` = one name or several separated by commas ("" = every solved analysis); an analysis that is not solved
    is reported by its setup only. `lang` = "cs" or "en". `fields` / `cases` choose the pictures (substring of a field name,
    names of cases; default the von Mises stress and |U| of the first `max_cases` = 4 cases). `pdf` also writes a PDF where PySide6
    is installed. `verification` adds the table of the verification benchmarks (command `verification`, about half a
    minute). `docx` also writes the same report as a Word document (.docx, the name of the HTML). Every report ends with the reproducibility block (versions, project SHA-256, mesh settings). Returns {html,
    pdf, analyses, images, problems}."""
    names = [n.strip() for n in analysis.split(",") if n.strip()] if analysis.strip() not in ("", "*") else solved_analyses(self)
    if not names:
        raise CommandError("report: no solved analysis (name one, or solve first)")
    known = {a.name for a in self.project_data().analyses}
    bad = [n for n in names if n not in known]
    if bad:
        raise CommandError(f"report: unknown analysis {', '.join(bad)} (analyses: {', '.join(sorted(known))})")
    if not path:
        stem = self.path.with_suffix("").with_suffix("") if self.path else Path.cwd() / "feab"
        path = f"{stem}_report.html"
    path = self.output_path(path, (".html", ".htm", ".pdf", ".docx"), "report")
    try:
        return make_report(self, names, path, pdf=pdf, docx=docx, lang=lang, fields=fields, cases=cases, images=images, title=title,
                           max_cases=max_cases, verification=verification)
    except ValueError as e:
        raise CommandError(f"report: {e}") from None
