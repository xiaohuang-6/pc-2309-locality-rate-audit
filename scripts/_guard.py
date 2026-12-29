"""Runtime guard and deterministic JSON utilities (no -O / PYTHONOPTIMIZE allowed)."""
import json
import os
import sys

if (not __debug__) or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is strictly refused.\n")
    sys.exit(2)


def assert_unoptimized() -> None:
    if (not __debug__) or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
        sys.stderr.write("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is strictly refused.\n")
        sys.exit(2)


def write_json(path: str, payload: dict) -> None:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(payload, fh, indent=2, sort_keys=True)
        fh.write("\n")


def arb_dict(val, digits: int = 30) -> dict:
    lo = float(val.lower().str(18, radius=False))
    hi = float(val.upper().str(18, radius=False))
    mid_str = val.str(digits, radius=False)
    rad_val = val.rad()
    return {
        "mid": mid_str,
        "interval_str": val.str(digits),
        "lower_f64": lo,
        "upper_f64": hi,
        "rad_upper_str": f"{float(rad_val):.3e}" if rad_val != 0 else "0",
    }
