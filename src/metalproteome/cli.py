"""Command-line entry points for analysis, export, and verification."""

from argparse import ArgumentParser
import csv
from pathlib import Path
from zipfile import BadZipFile

from .bundle import export_bundle, verify_bundle
from .core import UPLOAD_PROFILES
from .reference import organisms


def main(argv: list[str] | None = None) -> int:
    parser = ArgumentParser(prog="metalproteome")
    commands = parser.add_subparsers(dest="command", required=True)

    analysis = commands.add_parser("run", help="Analyze a FASTA and write a verified bundle")
    source = analysis.add_mutually_exclusive_group(required=True)
    source.add_argument("--input", type=Path, help="Protein FASTA")
    source.add_argument("--reference", help="Cataloged UniProt proteome ID")
    analysis.add_argument("--out", type=Path, required=True, help="New run directory")
    analysis.add_argument("--profile", choices=(*UPLOAD_PROFILES, "smegmatis"),
                          help="Profile for a local FASTA (default: plant)")
    analysis.add_argument("--match-reference", help="Match the uploaded FASTA against a supported UniProt proteome")
    analysis.add_argument("--evidence", type=Path, help="Optional site evidence TSV")
    analysis.add_argument("--annotations", type=Path, help="Optional functional annotation TSV")
    analysis.add_argument("--benchmark", type=Path, help="Optional external totals TSV for plant or cataloged laboratory runs")

    export = commands.add_parser("export", help="Repackage a completed run")
    export.add_argument("--run-dir", type=Path, required=True)
    export.add_argument("--out", type=Path, help="ZIP destination")

    verify = commands.add_parser("verify", help="Verify a results bundle")
    verify.add_argument("bundle", type=Path)

    catalog = commands.add_parser("organisms", help="List available reference proteomes")
    catalog.add_argument("--group", choices=("plant", "laboratory"))

    args = parser.parse_args(argv)
    try:
        if args.command == "run":
            from .pipeline import run, run_reference

            if args.reference:
                if args.profile is not None or args.match_reference:
                    raise ValueError("Reference runs use the profile from the organism catalog. --match-reference requires --input.")
                _, path = run_reference(args.reference, args.out, args.evidence, args.annotations, benchmark=args.benchmark)
            elif args.match_reference:
                _, path = run_reference(args.match_reference, args.out, args.evidence, args.annotations,
                                        fasta=args.input, profile=args.profile or "plant", benchmark=args.benchmark)
            else:
                _, path = run(args.input, args.out, args.profile or "plant", args.evidence, args.annotations,
                              benchmark=args.benchmark)
            print(path.resolve())
        elif args.command == "export":
            path = export_bundle(args.run_dir, args.out or args.run_dir / "results_bundle.zip")
            print(path.resolve())
        elif args.command == "verify":
            manifest = verify_bundle(args.bundle)
            print(f"Verified {len(manifest['files'])} result files.")
        else:
            print("proteome_id\tscientific_name\tstrain\tassembly")
            for item in organisms():
                group = "plant" if item.profile == "plant" else "laboratory"
                if args.group is None or args.group == group:
                    print(f"{item.proteome_id}\t{item.scientific_name}\t{item.strain}\t{item.assembly}")
    except (BadZipFile, OSError, ValueError, csv.Error) as error:
        parser.exit(1, f"metalproteome: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
