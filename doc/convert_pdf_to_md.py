#!/usr/bin/env python3
"""
Convert PDF documents to Markdown (.md) files using pymupdf4llm.

Usage:
    # Convert all PDFs in a directory (default: ./doc)
    python convert_pdf_to_md.py

    # Convert a specific PDF file
    python convert_pdf_to_md.py --input "doc/Q-MAT Computing Medial Axis Transform by Quadratic Error.pdf"

    # Convert with custom output path
    python convert_pdf_to_md.py --input "doc/Structural MAT.pdf" --output "doc/Structural MAT.md"

Requirements:
    pip install pymupdf4llm
"""

import argparse
import os
import sys
from pathlib import Path


def convert_pdf_to_md(pdf_path: Path, output_md_path: Path | None = None) -> Path:
    """Converts a single PDF file to a Markdown file using pymupdf4llm."""
    try:
        import pymupdf4llm
    except ImportError:
        print("Error: 'pymupdf4llm' is not installed.", file=sys.stderr)
        print("Please install it using: pip install pymupdf4llm", file=sys.stderr)
        sys.exit(1)

    pdf_path = Path(pdf_path).resolve()
    if not pdf_path.exists():
        raise FileNotFoundError(f"PDF file not found: {pdf_path}")

    if output_md_path is None:
        output_md_path = pdf_path.with_suffix(".md")
    else:
        output_md_path = Path(output_md_path).resolve()

    print(f"Converting '{pdf_path.name}' -> '{output_md_path.name}'...")
    md_text = pymupdf4llm.to_markdown(str(pdf_path))

    output_md_path.parent.mkdir(parents=True, exist_ok=True)
    with open(output_md_path, "w", encoding="utf-8") as f:
        f.write(md_text)

    print(f"Successfully created: {output_md_path} ({len(md_text):,} characters)")
    return output_md_path


def main():
    parser = argparse.ArgumentParser(
        description="Convert PDF document(s) to Markdown (.md) using pymupdf4llm."
    )
    parser.add_argument(
        "-i", "--input",
        type=str,
        default=None,
        help="Path to a PDF file or a directory containing PDF files."
    )
    parser.add_argument(
        "-o", "--output",
        type=str,
        default=None,
        help="Optional output Markdown file path (only used when --input is a single file)."
    )
    parser.add_argument(
        "-d", "--dir",
        type=str,
        default="doc",
        help="Directory to search for PDFs if no input file is specified (default: 'doc')."
    )

    args = parser.parse_args()

    # Determine targets
    if args.input:
        input_target = Path(args.input)
        if input_target.is_file():
            convert_pdf_to_md(input_target, Path(args.output) if args.output else None)
            return
        elif input_target.is_dir():
            target_dir = input_target
        else:
            print(f"Error: Target '{input_target}' does not exist.", file=sys.stderr)
            sys.exit(1)
    else:
        target_dir = Path(args.dir)

    if not target_dir.exists():
        print(f"Error: Directory '{target_dir}' does not exist.", file=sys.stderr)
        sys.exit(1)

    pdf_files = list(target_dir.glob("*.pdf"))
    if not pdf_files:
        print(f"No PDF files found in '{target_dir}'.")
        return

    print(f"Found {len(pdf_files)} PDF file(s) in '{target_dir}':")
    for pdf_file in pdf_files:
        convert_pdf_to_md(pdf_file)


if __name__ == "__main__":
    main()
