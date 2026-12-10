"""Exact scalar comparisons in the six-radius, one-energy theorem."""
from fractions import Fraction as F


def check() -> None:
    small = F(1, 10**28)
    transition = F("12.4") * (F(1, 4500) + F(1, 200000))
    localization = F(100, 99) * (1 - (1 + F(1, 2000) + F(2, 3)) * transition)
    assert localization - (1 + F(1, 2000)) * F("1.0048") == F(130801, 2430000000)
    assert 4500**2 * (1 + F(1, 2000)) < 4502**2
    assert 200000**2 * (1 + F(1, 2000)) < 200051**2

    initial_area_cap = F("1.0001") * 4502 * 200051
    assert initial_area_cap < 910000000 < 30200**2
    assert (F("1.0048") / F("1.0001") - 1) / (4502 * F("1.2")) > F("8.69e-7")
    assert F("1.0001") * 200051**2 < 201000**2
    assert 1 / (4 * F("3.1415")) < F(".08")

    c = 1 - F("1e-10")
    s = F("2e-12")
    t = F("3.5e-16")
    e = 1 + F("1.22e-7")
    assert c**2 * (1 - 30200 * s - t / c)**2 * e > 1
    assert (F("8.69e-7") - (e - 1)) / e > F("7.46e-7")
    assert 4 * F(".08") * t**2 / (s**2 * c**2) < F("1e-8")
    assert s * t / 4 > F("1.6") * small
    assert 16 / (2 * F("3.1415")) < F("1.6")**2

    m = 201001 * small
    assert 201000**2 * e < 201001**2
    assert (F(".49") - m) * (1 - m) > F(".489")
    a_star = F(".5") - F("3.4e-7")
    assert 0 < a_star - F(".49") < a_star < F(".51")
    assert a_star + F(".489") * F("7.46e-7") - 6 * small > F(".5") + F("2.4e-8")

    r1 = small**2
    protected = a_star + F(".49") * F("1e-8") + 20 * r1
    assert 8 * small + 16 * small**2 < 9 * small
    assert 16 * r1 < small
    assert F("3.4642")**2 > 12
    density = F("3.1415") / F("3.4642") / (1 + small)**2
    assert 1 - density < F(".0932")
    assert F(".0932")**6 < F("6.57e-7")
    assert (1 - protected - 10 * small) * (1 - F("6.57e-7")) > F(".5")
    print("PASS: finite localization, clipped-space buffer, count, and six packing levels.")
    print("All n >= 10^28 give normalized count > 1/2 + 2.4e-8 under Gamma >= 100/99.")


if __name__ == "__main__":
    check()
