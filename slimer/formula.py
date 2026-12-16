"""Chemical formula arithmetic, including the R group of generic lipids."""
from __future__ import annotations

import re
from collections import Counter

_TOKEN = re.compile(r"([A-Z][a-z]?)(\d*)")

# Element order used when writing formulas: Hill order for C and H, then the
# remaining elements alphabetically, with R last.
_FIRST = ("C", "H")
_LAST = ("R",)


# Atomic masses (g/mol) of the SLIME reactions in yeast-GEM; they reproduce the
# species and chain coefficients there to the last digit.
ELEMENT_MASS = {
    "C": 12.011, "H": 1.00794, "N": 14.00674, "O": 15.9994, "P": 30.973762,
    "S": 32.066, "Fe": 55.847, "Co": 58.9332, "K": 39.0983, "Na": 22.98977,
    "Mg": 24.305, "Ca": 40.078, "Cl": 35.4527, "Cu": 63.546, "Mn": 54.93805,
    "Zn": 65.39,
}


def mass(counts: Counter) -> float:
    """Molar mass in g/mol; R groups are not counted."""
    return sum(ELEMENT_MASS[e] * n for e, n in counts.items() if e != "R" and n)


def parse(formula: str | None) -> Counter:
    """Return the element counts of ``formula``; an empty formula gives no counts."""
    counts: Counter = Counter()
    if not formula:
        return counts
    pos = 0
    for match in _TOKEN.finditer(formula):
        if match.start() != pos:
            raise ValueError(f"cannot parse formula {formula!r}")
        element, number = match.groups()
        counts[element] += int(number) if number else 1
        pos = match.end()
    if pos != len(formula):
        raise ValueError(f"cannot parse formula {formula!r}")
    return counts


def write(counts: Counter) -> str:
    """Write element counts as a formula string; zero counts are left out."""
    elements = [e for e in counts if counts[e]]
    order = ([e for e in _FIRST if e in elements]
             + sorted(e for e in elements if e not in _FIRST + _LAST)
             + [e for e in _LAST if e in elements])
    parts = []
    for e in order:
        n = counts[e]
        if n < 0:
            raise ValueError(f"negative count for {e} in {dict(counts)}")
        parts.append(e if n == 1 else f"{e}{n}")
    return "".join(parts)


def acyl_r(label: str) -> Counter:
    """Element counts of the alkyl part R of an acyl chain ``C:D``.

    The acyl group is R-CO-; R of a chain with C carbons and D double bonds is
    C(C-1) H(2(C-1)+1-2D).
    """
    carbons, double_bonds = (int(x) for x in label.split(":"))
    return Counter({"C": carbons - 1, "H": 2 * (carbons - 1) + 1 - 2 * double_bonds})


def to_generic(formula: str, chains: list[str] | tuple[str, ...]) -> str:
    """Replace the alkyl part of each chain in ``formula`` by one R."""
    counts = parse(formula)
    for label in chains:
        counts.subtract(acyl_r(label))
        counts["R"] += 1
    return write(counts)


def to_specific(generic: str, chains: list[str] | tuple[str, ...]) -> str:
    """Replace one R per chain in ``generic`` by the alkyl part of that chain."""
    counts = parse(generic)
    if counts["R"] != len(chains):
        raise ValueError(f"{generic!r} has {counts['R']} R groups, {len(chains)} chains given")
    for label in chains:
        counts.update(acyl_r(label))
        counts["R"] -= 1
    return write(counts)
