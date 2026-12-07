"""Recheck the B3 endpoint using the support geometry of RM(3,9)."""

import json
from itertools import product
from pathlib import Path

import gate8b_rm_bounds as rm


def endpoints():
    spectra_dir = Path(__file__).resolve().parent
    assert rm.griesmer(5, 40) == 78
    assert rm.griesmer(6, 40) == 80
    assert rm.griesmer(7, 40) == 81
    with (spectra_dir / "gate8a_global_joint.json").open(encoding="utf-8") as inp:
        envelope = json.load(inp)["envelope"]
    exceptional_class = [7, -256, 0]
    other_max = max(
        hi
        for row in envelope
        if row["genus"] != exceptional_class
        for _, hi in row.get("integer_B3_with_rational_witness", [])
    )
    assert other_max == 75
    assert any(row["genus"] == exceptional_class for row in envelope)
    top = rm.enumerate_top_b3(76, 84)
    with (spectra_dir / "gate8b_rm_bounds.json").open(encoding="utf-8") as inp:
        assert top == json.load(inp)["anisotropic_h7_top_enumeration"]
    assert all(not top[str(b)]["solutions"] for b in range(79, 85))

    # The support lemma excludes weight 96 for every doubly even [78,9,36].
    # Independently check the four-dimensional elliptic calculation used in it.
    def elliptic_form(value):
        a, b, c, d = ((value >> i) & 1 for i in range(4))
        return (a*b + c + d + c*d) % 2

    singular = [a for a in range(1, 16) if elliptic_form(a) == 0]
    assert len(singular) == 5
    for bit in (1, 2, 4, 8):
        assert sum(bool(bit & value) for value in singular) % 2 == 0
    assert all(any((a & v).bit_count() % 2 == 0 for v in singular) for a in range(16))
    for b, count in ((78, 1), (77, 2), (76, 3)):
        solutions = top[str(b)]["solutions"]
        assert len(solutions) == count
        assert all(row["total_mod8_in_E78"] == 96 for row in solutions)
        print(f"B3={b}: all {len(solutions)} aggregate profiles require RM support 96")

    # At B3=75 the positive costs below or equal to 111 are the only choices.
    b = 75
    budget = 1011 - 12*b
    cells = [
        (side, i, cost)
        for side in (0, 1)
        for i in range(9 + side)
        for cost in [i*(i-2)*(2*i-3) if side == 0 else 2*i*(i-2)*(i-3)]
        if 0 < cost <= budget
    ]
    coset_sizes = {sum(parts) for parts in product(rm.RM37_ALL, repeat=3)}
    passed = []
    original_filters = []
    for counts in product(*(range(budget//cost + 1) for _, _, cost in cells)):
        if sum(count * cell[2] for count, cell in zip(counts, cells)) != budget:
            continue
        h, n = [0]*9, [0]*10
        for count, (side, i, _) in zip(counts, cells):
            (n if side else h)[i] = count
        h[2], r_h = divmod(57 - sum(i*v for i, v in enumerate(h)), 2)
        h[0] = 127 - sum(h)
        first = 336 - sum(i*v for i, v in enumerate(n))
        second = (831 - sum(i*i*v for i, v in enumerate(h))
                  - sum(i*i*v for i, v in enumerate(n)))
        n[3], r_3 = divmod(second - 2*first, 3)
        n[2], r_2 = divmod(first - 3*n[3], 2)
        n[0] = 384 - sum(n)
        if r_h or r_3 or r_2 or min(h+n) < 0:
            continue
        on_hull, off_hull = 1 + sum(h[1::2]), sum(n[1::2])
        if on_hull not in rm.RM37_H or off_hull not in coset_sizes:
            continue
        if on_hull + off_hull not in rm.RM39_ALLOWED:
            continue
        spectrum = {0: 1}
        spectrum.update({36+4*i: a for i, a in enumerate(h) if a})
        spectrum.update({34+4*i: a for i, a in enumerate(n) if a})
        dual = [sum(rm.K(75,k,w)*a for w,a in spectrum.items()) for k in range(76)]
        if any(v < 0 or v % 512 for v in dual):
            continue
        assert dual[:4] == [512, 0, 0, 512*b]
        if all((36+4*i) % 3 == 0 for i,a in enumerate(h) if a):
            continue
        original_filters.append((on_hull, off_hull))
        if on_hull + off_hull != 96:
            passed.append((on_hull, off_hull))
    print(f"B3=75 before support test: {original_filters}")
    assert len(original_filters) == 5 and not passed
    print(f"B3=75: {len(passed)} anisotropic aggregate profiles survive these checks")
    print(f"Other Gram classes: largest integer B3 passing the archived rational relaxation is {other_max}")
    print("Upper bounds: anisotropic h=7: B3 <= 74; actual length-75 code: B3 <= 75")


if __name__ == "__main__":
    endpoints()
