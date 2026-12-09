"""Tests for our random numbers: the published SplitMix64 outputs, ranges, and the spinner wheel."""

from polysoup.rng import Rng


def test_the_first_outputs_match_splitmix64s_reference():
    rng = Rng(0)
    assert [rng.next_u64() for _ in range(3)] == [0xE220A8397B1DCDAF, 0x6E789E6AA1B965F4, 0x06C45D188009454F]


def test_draws_stay_in_range():
    rng = Rng(7)
    for _ in range(1000):
        assert 0.0 <= rng.uniform() < 1.0
        assert 0 <= rng.below(5) < 5
        assert rng.exponential(2.0) >= 0.0


def test_the_wheel_never_picks_a_zero_weight_and_follows_the_weights():
    rng = Rng(11)
    picks = [rng.pick([0.0, 3.0, 0.0, 1.0]) for _ in range(4000)]
    assert set(picks) == {1, 3}
    assert 0.70 < picks.count(1) / len(picks) < 0.80  # weight 3 of 4


def test_the_same_seed_gives_the_same_stream():
    assert [Rng(42).next_u64() for _ in range(2)] == [Rng(42).next_u64() for _ in range(2)]


def test_a_chance_of_one_draws_nothing_and_a_half_comes_up_half_the_time():
    rng, untouched = Rng(5), Rng(5)
    assert all(rng.chance(1.0) for _ in range(10))
    assert rng.next_u64() == untouched.next_u64()  # ten certain chances took no numbers from the stream
    rng = Rng(7)
    assert 0.47 < sum(rng.chance(0.5) for _ in range(4000)) / 4000 < 0.53
