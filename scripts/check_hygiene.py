"""Hygiene checker: PYC_COUNT=0, LEAK_HITS=0, zero PDFs/.tex, balanced $/$$,
header & format checks for Markdown files (and optional --issue check).
"""
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _guard import assert_unoptimized

assert_unoptimized()

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
LEAK_PATTERNS = [
    re.compile(r"/pscratch/"),
    re.compile(r"/global/homes/"),
    re.compile(r"\bxhuang6\b"),
    re.compile(r"\blogin0\d\b"),
    re.compile(r"ghp_[A-Za-z0-9]{20,}"),
    re.compile(r"sk-[A-Za-z0-9]{20,}"),
    re.compile(r"OPENPHYSICS-BENCH CANARY GUID"),
]


def check_balanced_math(text: str, label: str) -> None:
    # Strip fenced code blocks and inline code spans before counting $ delimiters
    stripped = re.sub(r"```.*?```", "", text, flags=re.S)
    stripped = re.sub(r"`[^`\n]*`", "", stripped)
    # Remove escaped \$
    stripped = stripped.replace(r"\$", "")
    dd_count = stripped.count("$$")
    if dd_count % 2 != 0:
        raise AssertionError(f"{label}: unbalanced $$ count ({dd_count})")
    no_dd = stripped.replace("$$", "")
    d_count = no_dd.count("$")
    if d_count % 2 != 0:
        raise AssertionError(f"{label}: unbalanced $ count ({d_count})")
    if re.search(r"^>\s*```math", text, flags=re.M):
        raise AssertionError(f"{label}: forbidden '> ```math' block")


def main():
    pyc_count = 0
    leak_hits = 0
    pdf_hits = 0
    for dp, dns, fns in os.walk(ROOT):
        if ".git" in dp.split(os.sep):
            continue
        if "__pycache__" in dns:
            pyc_count += 1
        for fn in sorted(fns):
            if fn.endswith((".pyc", ".pyo")):
                pyc_count += 1
            if fn.lower().endswith((".pdf", ".tex", ".aux", ".dvi")):
                pdf_hits += 1
            full = os.path.join(dp, fn)
            rel = os.path.relpath(full, ROOT)
            if fn == "tz_verify" or fn.endswith((".o", ".png")):
                continue
            try:
                txt = open(full, "r", encoding="utf-8").read()
            except Exception:
                continue
            if rel != "scripts/check_hygiene.py":
                for pat in LEAK_PATTERNS:
                    if pat.search(txt):
                        sys.stderr.write(f"LEAK HIT in {rel}: {pat.pattern}\n")
                        leak_hits += 1
            if fn.endswith(".md"):
                check_balanced_math(txt, rel)
    print(f"PYC_COUNT={pyc_count} LEAK_HITS={leak_hits} PDF_TEX_HITS={pdf_hits}")
    if pyc_count or leak_hits or pdf_hits:
        sys.exit(1)

    if len(sys.argv) == 3 and sys.argv[1] == "--issue":
        ip = sys.argv[2]
        itxt = open(ip, "r", encoding="utf-8").read()
        check_balanced_math(itxt, ip)
        headers = re.findall(r"^### .*$", itxt, flags=re.M)
        nested = re.findall(r"^####+ ", itxt, flags=re.M)
        if len(headers) != 18:
            raise AssertionError(f"Expected 18 '### ' headers, got {len(headers)}: {headers}")
        if nested:
            raise AssertionError(f"Forbidden ####+ headers found: {nested}")
        print(f"ISSUE FORMAT OK: {len(headers)} headers, 0 nested, balanced math")


if __name__ == "__main__":
    main()
