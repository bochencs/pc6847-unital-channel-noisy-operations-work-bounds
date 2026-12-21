"""Check the stored files and replay the finite tests. Pass --pdf to rebuild."""
import argparse
from hashlib import sha256
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def verify_files(root):
    records = (root/"SHA256SUMS.txt").read_text().splitlines()
    for line in records:
        expected, name = line.split("  ", 1)
        actual = sha256((root/name).read_bytes()).hexdigest()
        if actual != expected:
            raise SystemExit("Checksum mismatch in "+name)
    print("Checksums verified for", len(records), "files", flush=True)


def rebuild_pdf(root):
    with TemporaryDirectory() as directory:
        for _ in range(3):
            subprocess.run(["pdflatex", "-no-shell-escape", "-halt-on-error",
                            "-interaction=nonstopmode", "-output-directory="+directory,
                            "thresholds.tex"], cwd=root/"source", check=True)
        pdf = Path(directory)/"thresholds.pdf"
        subprocess.run(["qpdf", "--check", pdf], check=True)
        supplied = root/"output/pdf/PC6847-thresholds.pdf"
        texts = [subprocess.check_output(["pdftotext", "-layout", p, "-"])
                 for p in (pdf, supplied)]
        if texts[0] != texts[1]:
            raise SystemExit("Extracted texts differ. Check the TeX version and pagination.")
        print("Rebuilt PDF has matching extracted text.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdf", action="store_true", help="rebuild and compare the PDF")
    args = parser.parse_args()
    root = Path(__file__).resolve().parent
    verify_files(root)
    for test in sorted((root/"checks").glob("check_*.py")):
        print("\n"+test.name, flush=True)
        subprocess.run([sys.executable, "-B", test], cwd=root, check=True)
    if args.pdf:
        rebuild_pdf(root)

