from itertools import chain

import pytest

from ooc import (
    MultiplicativePartition,
    SequenceSpace,
    act,
    euler_phi,
    num_classes_burnside,
    num_classes_prime,
    orbit,
    stabilizer,
    units,
)


def test_units_and_phi():
    assert units(7) == [1, 2, 3, 4, 5, 6]
    assert units(12) == [1, 5, 7, 11]
    assert units(16) == [1, 3, 5, 7, 9, 11, 13, 15]
    assert [euler_phi(n) for n in (1, 2, 9, 13, 16, 19)] == [1, 1, 6, 12, 8, 18]


def test_action_stays_in_space():
    for n, w in [(7, 3), (12, 4), (16, 4)]:
        s = SequenceSpace(n, w)
        for x in s:
            for k in units(n):
                assert act(k, x, n) in s


def test_action_axioms():
    # Definition 5: 1*X = X and (gh)*X = g*(h*X).
    n = 12
    for x in SequenceSpace(n, 4):
        assert act(1, x, n) == x
        for g in units(n):
            for h in units(n):
                assert act(g * h % n, x, n) == act(g, act(h, x, n), n)


def test_s73_matches_eq10():
    # Section III: S_{7,3} has two complete classes of size 6 and one
    # incomplete class with three members.
    p = MultiplicativePartition(7, 3)
    assert len(p) == 3
    assert p.size_distribution() == {6: 2, 3: 1}
    assert len(p.complete) == 2 and len(p.incomplete) == 1
    assert p.class_of((0, 1, 6)).members == ((0, 1, 6), (0, 2, 5), (0, 3, 4))
    assert p.class_of((0, 1, 3)).members == (
        (0, 1, 3), (0, 1, 5), (0, 2, 3), (0, 2, 6), (0, 4, 5), (0, 4, 6)
    )


def test_s16_4_matches_section_iv():
    # Section IV: 455 sequences in 69 classes; 48 complete of size 8 and
    # 21 incomplete: 15 of size 4, 5 of size 2 and 1 of size 1.
    p = MultiplicativePartition(16, 4)
    assert len(p.space) == 455
    assert len(p) == 69
    assert p.size_distribution() == {8: 48, 4: 15, 2: 5, 1: 1}
    assert len(p.complete) == 48 and len(p.incomplete) == 21


def test_s19_5_matches_section_iv():
    # Section IV: 168 complete classes of size 18 and 4 incomplete of size 9.
    p = MultiplicativePartition(19, 5)
    assert len(p.space) == 3060
    assert p.size_distribution() == {18: 168, 9: 4}


def test_s13_3_complete_class():
    # Section IV, Table IV: [{0,1,4}] in S_{13,3} is complete with 12 members.
    c = MultiplicativePartition(13, 3).class_of((0, 1, 4))
    assert c.is_complete and c.size == 12


def test_prime_vs_composite_example():
    # Section III: S_{11,4} has 12 classes of size 10, while S_{12,4}
    # has 52 classes of sizes 4, 2 and 1.
    assert MultiplicativePartition(11, 4).size_distribution() == {10: 12}
    p = MultiplicativePartition(12, 4)
    assert len(p) == 52
    assert set(p.size_distribution()) == {4, 2, 1}


@pytest.mark.parametrize("n,w", [(7, 3), (9, 3), (12, 4), (15, 4), (16, 4), (13, 5)])
def test_partition_properties(n, w):
    p = MultiplicativePartition(n, w)
    phi = euler_phi(n)
    all_members = list(chain.from_iterable(c.members for c in p))
    # The classes are disjoint and cover S_{n,w}.
    assert sorted(all_members) == list(p.space)
    for c in p:
        # Orbit-stabilizer theorem.
        assert c.size * len(c.stabilizer) == phi
        assert phi % c.size == 0
        assert c.representative == min(c.members)
        assert list(c.members) == orbit(c.representative, n)
        assert list(c.stabilizer) == stabilizer(c.representative, n)
        for y, k in c.multipliers.items():
            assert act(k, c.representative, n) == y


@pytest.mark.parametrize("n", [2, 3, 5, 7, 11, 13, 17, 19, 23])
def test_theorem1_formula_for_primes(n):
    for w in range(1, n + 1):
        if n > 13 and not 2 <= w <= 6:
            continue  # keep runtime short
        assert num_classes_prime(n, w) == len(MultiplicativePartition(n, w))


@pytest.mark.parametrize("n,w", [(8, 3), (9, 4), (10, 4), (12, 4), (15, 3), (16, 4)])
def test_burnside_count_composite(n, w):
    assert num_classes_burnside(n, w) == len(MultiplicativePartition(n, w))


def test_theorem1_rejects_composite():
    with pytest.raises(ValueError):
        num_classes_prime(12, 4)
