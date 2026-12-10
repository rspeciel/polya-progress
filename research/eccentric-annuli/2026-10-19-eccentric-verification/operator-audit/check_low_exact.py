"""Replay every original low anchor with an exact phase-lift comparison.

The accepted module is loaded unchanged except that its sole bare Decimal
upper comparison is replaced, in memory, by an exact Fraction comparison.
No source or certificate in the original verification bundle is written.
"""
from decimal import Decimal
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import json
import platform
import sys
import time
import types

BASE = Path(__file__).resolve().parent
BUNDLE = BASE.parents[1] / "2026-10-18-eccentric-proof-simplification" / "verification"
SOURCE = BUNDLE / "certification_interval.py"
COVER = BUNDLE / "certification_cover_20.jsonl"
NEEDLE = "b.hi<nextb.lo+1"
REPLACEMENT = "_strict_lift_upper(b.hi,nextb.lo)"
source_bytes = SOURCE.read_bytes()
source = source_bytes.decode()
assert source.count(NEEDLE) == 1
transformed = source.replace(NEEDLE, REPLACEMENT)
lift_count = 0
minimum_lift_gap = None


def strict_lift_upper(upper, next_lower):
    global lift_count, minimum_lift_gap
    gap = F(next_lower) + 1 - F(upper)
    assert gap > 0, ("exact phase-lift comparison failed", upper, next_lower)
    lift_count += 1
    minimum_lift_gap = gap if minimum_lift_gap is None else min(minimum_lift_gap, gap)
    return True


module = types.ModuleType("certification_interval")
module.__file__ = str(SOURCE)
module.__dict__["_strict_lift_upper"] = strict_lift_upper
sys.modules[module.__name__] = module
exec(compile(transformed, str(SOURCE) + "[exact-lift]", "exec"), module.__dict__)

started = time.monotonic()
last = {}
counts = {"disk": 0, "phase": 0}
minimum_phase_margin = None
maximum_input_digits = 0
zero_inner = 0
for line in COVER.read_text().splitlines():
    z = json.loads(line)
    j = z["j"]
    u, v, k, mu = (F(z[h]) for h in ("u", "v", "k", "mu"))
    assert u == last.get(j, F(0)) and 0 <= u < v < 1
    assert k * k * (1 - v * v) >= 4 * j and 0 <= mu <= u * k
    last[j] = v
    for field in ("u", "v", "k", "mu"):
        digits = len(Decimal(z[field]).as_tuple().digits)
        maximum_input_digits = max(maximum_input_digits, digits)
        assert digits <= 120
    A = module.data(z["k"])
    B = module.data(z["mu"])
    if z["method"] == "disk":
        assert A["D"] - B["D"] < j
    else:
        assert z["method"] == "phase" and mu > 0
        result = module.screen(z["k"], z["mu"], j)
        margin = result["margin"].lo
        assert margin > 0
        minimum_phase_margin = (
            margin if minimum_phase_margin is None else min(minimum_phase_margin, margin)
        )
    if mu == 0:
        assert z["method"] == "disk"
        zero_inner += 1
    counts[z["method"]] += 1
    if sum(counts.values()) % 100 == 0:
        print("checked", sum(counts.values()), "seconds", round(time.monotonic() - started, 2), flush=True)

assert set(last) == set(range(3, 100))
for j, v in last.items():
    assert v * v >= 1 - F(j, 100) or v >= F(8 * j, 8 * j + 9)
assert counts == {"disk": 716, "phase": 322}
assert zero_inner == 97
receipt = {
    "status": "passed",
    "date_pacific": "2026-10-19",
    "scope": "all original low anchors, full Bessel/phase/tail/correlation replay, exact coverage, exact phase-lift upper comparison",
    "counts": counts,
    "zero_inner_disk_anchors": zero_inner,
    "minimum_phase_margin_lower": str(minimum_phase_margin),
    "exact_phase_lift_comparisons": lift_count,
    "minimum_exact_lift_gap": str(minimum_lift_gap),
    "minimum_exact_lift_gap_decimal_approximation": str(
        Decimal(minimum_lift_gap.numerator) / Decimal(minimum_lift_gap.denominator)
    ),
    "maximum_input_decimal_digits": maximum_input_digits,
    "original_source_sha256": sha256(source_bytes).hexdigest(),
    "transformed_source_sha256": sha256(transformed.encode()).hexdigest(),
    "replacement_count": source.count(NEEDLE),
    "original_expression": NEEDLE,
    "replacement_expression": REPLACEMENT,
    "cover_sha256": sha256(COVER.read_bytes()).hexdigest(),
    "checker_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
    "python": platform.python_version(),
    "numpy": module.np.__version__,
    "elapsed_seconds": time.monotonic() - started,
}
(BASE / "low_exact_replay.json").write_text(json.dumps(receipt, indent=2) + "\n")
print(json.dumps(receipt, indent=2), flush=True)
