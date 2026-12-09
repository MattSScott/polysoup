"""Our own random numbers (SplitMix64, Steele, Lea and Flood 2014), so a compiled port draws the same ones."""

import math

MASK = 2**64 - 1  # numbers are 64-bit unsigned integers


class Rng:
    """A seeded stream of random numbers: every draw in a run comes from one of these."""

    def __init__(self, seed: int) -> None:
        self.state = seed & MASK

    def next_u64(self) -> int:
        """The next 64-bit number in the stream."""
        self.state = (self.state + 0x9E3779B97F4A7C15) & MASK
        mixed = self.state
        mixed = ((mixed ^ (mixed >> 30)) * 0xBF58476D1CE4E5B9) & MASK
        mixed = ((mixed ^ (mixed >> 27)) * 0x94D049BB133111EB) & MASK
        return mixed ^ (mixed >> 31)

    def uniform(self) -> float:
        """A number in [0, 1), from the top 53 bits."""
        return (self.next_u64() >> 11) * 2.0**-53

    def chance(self, probability: float) -> bool:
        """True with this probability. A certain outcome (1) draws nothing, so thinning at 1 leaves the stream as is."""
        return probability == 1 or self.uniform() < probability

    def below(self, count: int) -> int:
        """A whole number in [0, count): multiply and shift (bias below count / 2^64)."""
        return (self.next_u64() * count) >> 64

    def exponential(self, rate: float) -> float:
        """A waiting time with the given rate: average 1 / rate."""
        return -math.log(1.0 - self.uniform()) / rate

    def pick(self, weights: list[float]) -> int:
        """An index, each with chance its weight over the total (a spinner wheel); never one of weight zero."""
        spin = self.uniform() * math.fsum(weights)  # exactly rounded, so a port spins the same wheel
        for index, weight in enumerate(weights):
            if spin < weight:
                return index
            spin -= weight
        return max(index for index, weight in enumerate(weights) if weight > 0)  # rounding at the very top

    def poisson(self, mean: float) -> int:
        """A Poisson count with this mean (Knuth: multiply uniforms until below e^(-mean)); exact, for small means."""
        if mean > 700:
            raise ValueError(f"mean {mean}: e^(-mean) underflows; Knuth's method is for small means")
        limit, count, product = math.exp(-mean), 0, self.uniform()
        while product > limit:
            count += 1
            product *= self.uniform()
        return count
