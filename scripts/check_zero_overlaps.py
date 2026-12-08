"""Cross-check the five saved zero tables. This does not replace the contour counts."""
import hashlib
import json
from itertools import accumulate
from pathlib import Path


OUTPUT = Path(__file__).resolve().parents[1] / "output"


def read(name):
    return json.loads((OUTPUT / name).read_text())


def check():
    pair = read("two_cubic_zeros_8192.json")
    assert [row["conductor"] for row in pair] == [23, 108]
    for row in pair:
        conductor = row["conductor"]
        assert row["height"] == 8192 and row["grid_denominator"] == 64
        lower = list(accumulate(row["bracket_lower_deltas"]))
        assert len(lower) == row["positive_zeros"]
        assert 0 < lower[0] and lower[-1] < 8192 * 64
        assert all(a < b for a, b in zip(lower, lower[1:]))
        encoded = b"".join(x.to_bytes(4, "little") for x in lower)
        assert hashlib.sha256(encoded).hexdigest() == row["brackets_sha256"]
        earlier = ([(2048, "level23_zeros_2048.json"), (4096, "level23_zeros_4096.json")]
                   if conductor == 23 else [(512, "level108_zeros.json")])
        for height, name in earlier:
            table = read(name)
            assert table["height"] == height and table["grid_denominator"] == 64
            prefix = [[x, x+1] for x in lower if x < 64*height]
            assert len(prefix) == table["positive_zeros"] and prefix == table["bracket_numerators"]
            print(f"Conductor {conductor}, height {height}: {len(prefix)} matching brackets")

    family = read("class_three_zeros.json")
    assert family["height"] == 2048 and family["grid_denominator"] == 128
    tables = {row["discriminant"]: row for row in family["fields"]}
    assert len(tables) == len(family["fields"]) == 16
    for row in tables.values():
        pairs = row["bracket_numerators"]
        assert len(pairs) == row["positive_zeros"]
        assert all(0 <= x < y <= 128*2048 for x, y in pairs)
        assert all(y <= u for (_, y), (u, _) in zip(pairs, pairs[1:]))
    single = read("level23_zeros_2048.json")["bracket_numerators"]
    assert tables[-23]["bracket_numerators"] == [[2*x, 2*y] for x, y in single]
    print("The class theta and eta brackets agree after conversion to a common denominator.")


if __name__ == "__main__":
    check()
