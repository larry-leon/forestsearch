"""Render a Table 1 edition, verify its review bundle and optionally deliver local copies."""

import argparse
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import zipfile


STUDY = Path(__file__).resolve().parent
REPO = STUDY.parents[1]
SCRIPTS = ("trial.R", "run_campaign.R", "run.sh", "check_configuration.R", "check_aggregation.R",
           "aggregate.R", "check_results.R", "build_report.py", "finish.sh", "publish.py", "commit_final.sh")
MODULES = ("mr_exp_mr_calibration", "mr_exp_blocked_calibration", "mr_exp_forest_identifier",
           "mr_exp_native_reference", "mr_exp_native_calibration")


def digest(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def publish_copy(source, destination):
    """Publish complete files atomically. A different pre-existing edition stays intact."""
    if destination.is_file():
        if digest(source) != digest(destination):
            raise FileExistsError(f"Different edition already exists at {destination}")
        return
    with tempfile.NamedTemporaryFile(dir=destination.parent, prefix=".table1_") as pending:
        with source.open("rb") as stream:
            shutil.copyfileobj(stream, pending)
        pending.flush()
        os.fsync(pending.fileno())
        os.chmod(pending.name, 0o644)
        os.link(pending.name, destination)
    if digest(source) != digest(destination):
        raise ValueError(f"Copy verification failed at {destination}")


def verify_pdf(pdf):
    info = subprocess.check_output(["pdfinfo", pdf], text=True)
    pages = int(re.search(r"^Pages:\s+(\d+)$", info, flags=re.MULTILINE)[1])
    content = subprocess.check_output(["pdftotext", "-layout", pdf, "-"], text=True)
    words = " ".join(content.lower().split())
    for phrase in ("grf", "dina", "biomarker positive", "calibrated ordinary", "mean selected size"):
        if words.count(phrase) < 2:
            raise ValueError(f"Missing table text in PDF: {phrase}")
    if pages < 2:
        raise ValueError("Report PDF does not contain both tabulated analyses")
    return pages


def verify_archive(archive, members):
    with zipfile.ZipFile(archive) as bundle:
        if set(bundle.namelist()) != set(members) or len(bundle.namelist()) != len(members):
            raise ValueError(f"Unexpected contents in {archive}")
        if bundle.testzip() is not None:
            raise ValueError(f"Review archive failed CRC verification: {archive}")
        for name, source in members.items():
            with bundle.open(name) as entry:
                if hashlib.file_digest(entry, "sha256").hexdigest() != digest(source):
                    raise ValueError(f"Archive member differs from source: {name}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("qmd", type=Path, help="Self-contained QMD beside the two fragments and results/")
    parser.add_argument("--downloads", action="store_true", help="Copy all three artifacts to both review locations")
    args = parser.parse_args()
    qmd = args.qmd.resolve()
    if not qmd.is_relative_to(STUDY) or not qmd.name.startswith("REPORT_") or qmd.suffix != ".qmd":
        raise ValueError("Expected a versioned report QMD in the study")
    if (REPO != Path.home() / "Documents/GitHub/forestsearch"
        or subprocess.check_output(["git", "-C", REPO, "branch", "--show-current"], text=True).strip()
            != "experimental/mr-development"):
        raise ValueError("Authorized repository or branch differs")
    edition = qmd.parent
    checkpoint = "_checkpoint_" in qmd.stem
    packed = "checkpoint_records.rds" if checkpoint else "production_records.rds"
    support = [qmd, edition / "table_grf.qmd", edition / "table_dina.qmd",
               *(edition / "results" / name for name in
                 ("selection.csv", "availability.csv", "nonreturns.csv", "summary.csv", "verification.txt", packed)),
               *(STUDY / "results" / name for name in
                 ("configuration_check.csv", "production_settings.csv", "launch_capacity.csv")),
               *(STUDY / name for name in SCRIPTS),
               REPO / "development_experimental/mr_exp_forestsearch_ci.R",
               *(REPO / "development_experimental/mr_exp" / (name + ".R") for name in MODULES)]
    if not all(p.is_file() for p in support):
        raise FileNotFoundError([str(p) for p in support if not p.is_file()])
    pdf = qmd.with_suffix(".pdf")
    archive = qmd.with_suffix(".zip")
    with tempfile.TemporaryDirectory(prefix="forestsearch-table1-render-") as scratch:
        scratch = Path(scratch)
        if not pdf.exists():
            shutil.copyfile(qmd, scratch / qmd.name)
            subprocess.run(["quarto", "render", qmd.name, "--to", "pdf", "--no-execute"],
                           cwd=scratch, check=True)
            verify_pdf(scratch / pdf.name)
            publish_copy(scratch / pdf.name, pdf)
        pages = verify_pdf(pdf)
        members = {p.relative_to(REPO).as_posix(): p for p in [*support, pdf]}
        if not archive.exists():
            with zipfile.ZipFile(scratch / archive.name, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as bundle:
                for name, source in members.items():
                    bundle.write(source, arcname=name)
            verify_archive(scratch / archive.name, members)
            publish_copy(scratch / archive.name, archive)
        verify_archive(archive, members)
    print(f"Verified {pages}-page PDF and all {len(members)} archive members.")
    for file in (qmd, pdf, archive):
        print(digest(file), file)
    if args.downloads:
        for folder in (Path.home() / "Downloads", Path.home() / "Downloads/mr_parallel"):
            folder.mkdir(parents=True, exist_ok=True)
            for file in (qmd, pdf, archive):
                destination = folder / file.name
                publish_copy(file, destination)
                print(digest(destination), destination)


if __name__ == "__main__":
    main()
