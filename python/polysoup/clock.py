"""The clock: Gillespie's direct method (1977) over the mechanisms, an event-driven loop.

Every candidate event has its own exponential stopwatch; the first to ring happens. The earliest of them rings after an
exponential wait at the total rate, and each kind wins with chance its rate over the total. After every event the
counts change, so the rates are read again; stopwatches have no memory, so nothing is lost by restarting them."""

import math
from collections import Counter

from polysoup.mechanisms import Conditions, Mechanism
from polysoup.rng import Rng
from polysoup.soup import Soup


class Clock:
    """Races the mechanisms in continuous time; one unit of time is one sweep."""

    def __init__(self, mechanisms: list[Mechanism], conditions: Conditions) -> None:
        self.mechanisms = mechanisms
        self.conditions = conditions

    def rates(self, soup: Soup) -> list[float]:
        """Each mechanism's total rate now."""
        return [mechanism.rate(soup, self.conditions) for mechanism in self.mechanisms]

    def fire(self, soup: Soup, rng: Rng, rates: list[float]) -> str:
        """Pick the kind that rang (the spinner wheel), let it happen, and name the outcome."""
        mechanism = self.mechanisms[rng.pick(rates)]
        return f"{mechanism.name}: {mechanism.attempt(soup, self.conditions, rng)}"

    def run(self, soup: Soup, rng: Rng, duration: float) -> Counter[str]:
        """Let the soup evolve for a stretch of time; return the tally of what happened."""
        tally: Counter[str] = Counter()
        time = 0.0
        while True:
            rates = self.rates(soup)
            total = math.fsum(rates)  # exactly rounded: the same in every language and Python version
            if total == 0:
                return tally  # nothing can happen any more
            time += rng.exponential(total)
            if time > duration:
                return tally
            tally[self.fire(soup, rng, rates)] += 1
