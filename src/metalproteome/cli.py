"""Command-line entry points for analysis, export, and verification."""

from argparse import ArgumentParser
import csv
from pathlib import Path
from zipfile import BadZipFile

from .bundle import export_bundle, verify_bundle
from .core import PROFILES


def main(argv: list[str] | None = None) -> int:
    parser = ArgumentParser(prog="metalproteome")
    commands = parser.add_subparsers(dest="command", required=True)

    analysis = commands.add_parser("run", help="Analyze a FASTA and write a verified bundle")
    analysis.add_argument("--input", type=Path, required=True, help="Protein FASTA")
    analysis.add_argument("--out", type=Path, required=True, help="New run directory")
    analysis.add_argument("--profile", choices=PROFILES, default="plant")
    analysis.add_argument("--evidence", type=Path, help="Optional site evidence TSV")
    analysis.add_argument("--annotations", type=Path, help="Optional functional annotation TSV")

    export = commands.add_parser("export", help="Repackage a completed run")
    export.add_argument("--run-dir", type=Path, required=True)
    export.add_argument("--out", type=Path, help="ZIP destination")

    verify = commands.add_parser("verify", help="Verify a results bundle")
    verify.add_argument("bundle", type=Path)

    args = parser.parse_args(argv)
    try:
        if args.command == "run":
            from .pipeline import run

            _, path = run(args.input, args.out, args.profile, args.evidence, args.annotations)
            print(path.resolve())
        elif args.command == "export":
            path = export_bundle(args.run_dir, args.out or args.run_dir / "results_bundle.zip")
            print(path.resolve())
        else:
            manifest = verify_bundle(args.bundle)
            print(f"Verified {len(manifest['files'])} result files.")
    except (BadZipFile, OSError, ValueError, csv.Error) as error:
        parser.exit(1, f"metalproteome: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
