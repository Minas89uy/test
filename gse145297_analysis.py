from __future__ import annotations

import argparse
import csv
import gzip
import urllib.request
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Optional

SOFT_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE145nnn/GSE145297/soft/"
    "GSE145297_family.soft.gz"
)


@dataclass
class SampleMetadata:
    accession: str
    title: Optional[str] = None
    source_name: Optional[str] = None
    organism: Optional[str] = None
    library_strategy: Optional[str] = None
    characteristics: Dict[str, List[str]] = field(default_factory=dict)

    def characteristic_string(self) -> str:
        """Join characteristics into a semicolon-delimited string."""
        parts: List[str] = []
        for key, values in sorted(self.characteristics.items()):
            parts.append(f"{key}: {', '.join(values)}")
        return "; ".join(parts)


def download_soft(output_path: Path, *, force: bool = False) -> Path:
    """Download the GSE145297 SOFT file to ``output_path``."""
    if output_path.exists() and not force:
        return output_path

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with urllib.request.urlopen(SOFT_URL) as response, output_path.open("wb") as fh:
        while True:
            chunk = response.read(8192)
            if not chunk:
                break
            fh.write(chunk)
    return output_path


def _open_soft(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("rt", encoding="utf-8", errors="replace")


def parse_soft(path: Path) -> List[SampleMetadata]:
    """Parse a GEO SOFT file into a list of ``SampleMetadata`` records."""
    samples: List[SampleMetadata] = []
    current: Optional[SampleMetadata] = None

    def add_sample():
        if current is not None:
            samples.append(current)

    with _open_soft(path) as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\n")
            if not line:
                continue

            if line.startswith("^SAMPLE"):
                add_sample()
                accession = line.split("=", 1)[1].strip()
                current = SampleMetadata(accession=accession)
                continue

            if current is None or not line.startswith("!Sample_"):
                continue

            _, rest = line.split("Sample_", 1)
            if " = " not in rest:
                continue
            key, value = rest.split(" = ", 1)
            value = value.strip()

            if key == "title":
                current.title = value
            elif key == "source_name_ch1":
                current.source_name = value
            elif key == "organism_ch1":
                current.organism = value
            elif key == "library_strategy":
                current.library_strategy = value
            elif key.startswith("characteristics_ch1"):
                char_key, char_val = _split_characteristic(value)
                current.characteristics.setdefault(char_key, []).append(char_val)

        add_sample()

    return samples


def _split_characteristic(value: str) -> tuple[str, str]:
    if ":" in value:
        key, val = value.split(":", 1)
        return key.strip(), val.strip()
    return "characteristic", value.strip()


def summarize_characteristics(samples: Iterable[SampleMetadata]) -> Dict[str, Counter]:
    summary: Dict[str, Counter] = defaultdict(Counter)
    for sample in samples:
        for key, values in sample.characteristics.items():
            for value in values:
                summary[key][value] += 1
    return summary


def write_metadata_csv(samples: List[SampleMetadata], path: Path) -> None:
    if not samples:
        return

    path.parent.mkdir(parents=True, exist_ok=True)
    all_keys = sorted({k for s in samples for k in s.characteristics})
    fieldnames = [
        "accession",
        "title",
        "source_name",
        "organism",
        "library_strategy",
        "characteristics",
        *all_keys,
    ]

    with path.open("w", newline="", encoding="utf-8") as csvfile:
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()
        for sample in samples:
            row = {
                "accession": sample.accession,
                "title": sample.title,
                "source_name": sample.source_name,
                "organism": sample.organism,
                "library_strategy": sample.library_strategy,
                "characteristics": sample.characteristic_string(),
            }
            for key in all_keys:
                row[key] = "; ".join(sample.characteristics.get(key, []))
            writer.writerow(row)


def write_summary_tsv(summary: Dict[str, Counter], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as tsvfile:
        writer = csv.writer(tsvfile, delimiter="\t")
        writer.writerow(["characteristic", "value", "count"])
        for characteristic, counter in sorted(summary.items()):
            for value, count in counter.most_common():
                writer.writerow([characteristic, value, count])


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Download and parse the GSE145297 GEO SOFT file, producing metadata "
            "and characteristic summaries."
        )
    )
    parser.add_argument(
        "--soft-path",
        type=Path,
        help="Existing SOFT file to parse. If omitted, the script downloads it automatically.",
    )
    parser.add_argument(
        "--data-dir",
        type=Path,
        default=Path("data"),
        help="Directory for downloaded SOFT data (default: data).",
    )
    parser.add_argument(
        "--metadata-out",
        type=Path,
        default=Path("analysis") / "gse145297_metadata.csv",
        help="Output path for the sample metadata CSV.",
    )
    parser.add_argument(
        "--summary-out",
        type=Path,
        default=Path("analysis") / "gse145297_characteristics.tsv",
        help="Output path for the characteristic summary TSV.",
    )
    parser.add_argument(
        "--force-download",
        action="store_true",
        help="Redownload the SOFT file even if it already exists.",
    )
    return parser


def main(args: Optional[argparse.Namespace] = None) -> None:
    parser = build_arg_parser()
    if args is None:
        args = parser.parse_args()

    if args.soft_path:
        soft_path = args.soft_path
    else:
        soft_path = args.data_dir / "GSE145297_family.soft.gz"
        download_soft(soft_path, force=args.force_download)

    samples = parse_soft(soft_path)
    write_metadata_csv(samples, args.metadata_out)
    summary = summarize_characteristics(samples)
    write_summary_tsv(summary, args.summary_out)

    print(f"Parsed {len(samples)} samples from {soft_path}")
    print(f"Sample metadata written to {args.metadata_out}")
    print(f"Characteristic summary written to {args.summary_out}")


if __name__ == "__main__":
    main()
