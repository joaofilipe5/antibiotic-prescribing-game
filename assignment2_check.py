"""Numerical check of the results in Assignment 2 (antibiotic prescribing game).

Model of Colman et al. (2019): the payoff of doctor i is
    J_i = phi * (p_i * (1 - q) - 1),
where p_i is the share of symptomatic patients that doctor i treats and q is the
average share over all n doctors. Our extension adds a regulator who charges a
penalty s per prescription and pays an enforcement cost.

Nothing here uses the closed-form results of the report: equilibria are found by
search, and the formulas are only printed next to them for comparison.

Run:  python3 assignment2_check.py      (standard library only)
"""
from itertools import product

PHI = 0.5     # probability that a symptomatic patient has a bacterial infection
KAPPA = 0.08  # enforcement cost of the regulator, per unit of penalty, per doctor


def payoff(p_i, others_sum, n, s=0.0):
    """Payoff of a doctor who treats a share p_i; others_sum is the sum of the other shares."""
    q = (p_i + others_sum) / n
    return PHI * (p_i * (1 - q) - 1) - s * p_i


def argmax(f, lo, hi, iters=60):
    """Maximiser of a concave function on [lo, hi] (ternary search)."""
    for _ in range(iters):
        a, b = lo + (hi - lo) / 3, hi - (hi - lo) / 3
        if f(a) < f(b):
            lo = a
        else:
            hi = b
    return (lo + hi) / 2


def best_response(others_sum, n, s=0.0):
    """Share that maximises a doctor's payoff, given what the others do."""
    return argmax(lambda p: payoff(p, others_sum, n, s), 0.0, 1.0)


def symmetric_nash(n, s=0.0):
    """Share p that is a best response to all other doctors playing p (bisection)."""
    lo, hi = 0.0, 1.0
    for _ in range(60):
        mid = (lo + hi) / 2
        if best_response((n - 1) * mid, n, s) > mid:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def health(p, n):
    """Health payoff per doctor (no penalty) when all n doctors treat a share p."""
    return payoff(p, (n - 1) * p, n)


def regulator_payoff(s, n):
    """Health of all patients minus the enforcement cost, when the doctors respond to s."""
    return n * health(symmetric_nash(n, s), n) - n * KAPPA * s


def pure_nash_finite(n):
    """Pure Nash equilibria when each doctor always treats (1) or never treats (0)."""
    equilibria = []
    for profile in product((0, 1), repeat=n):
        total = sum(profile)
        if all(payoff(a, total - a, n) >= payoff(1 - a, total - a, n) - 1e-12 for a in profile):
            equilibria.append(profile)
    return equilibria


def main():
    print(f"phi = {PHI}, kappa = {KAPPA}\n")

    print("1. Game of Colman et al. (a doctor takes q as given)")
    for q in (0.0, 0.5, 0.9, 1.0):
        print(f"   q = {q:.1f}: payoff of T minus payoff of U = {PHI * (1 - q):+.3f}")
    q_opt = argmax(lambda q: PHI * (q * (1 - q) - 1), 0.0, 1.0)
    print(f"   Nash equilibrium q = 1: payoff per doctor = {-PHI:.3f}")
    print(f"   social optimum  q = {q_opt:.3f}: payoff per doctor = {PHI * (q_opt * (1 - q_opt) - 1):.3f}\n")

    print("2. Finite games (always treat or never treat)")
    for n in (2, 10):
        equilibria = pure_nash_finite(n)
        treaters = sorted({sum(e) for e in equilibria})
        best_m = max(range(n + 1), key=lambda m: m * payoff(1, m - 1, n) + (n - m) * payoff(0, m, n))
        print(f"   n = {n:2d}: {len(equilibria)} pure Nash equilibria, with {treaters} doctors treating; "
              f"social optimum has {best_m} treating")
    print("   n =  2, mixed strategies: expected payoff of D1 when D2 plays T with probability p2")
    for p2 in (0.0, 0.5, 0.99, 1.0):
        treat = p2 * payoff(1, 1, 2) + (1 - p2) * payoff(1, 0, 2)
        dont = p2 * payoff(0, 1, 2) + (1 - p2) * payoff(0, 0, 2)
        print(f"      p2 = {p2:.2f}: T gives {treat:.4f}, U gives {dont:.4f}")

    print("\n3. Continuous-kernel games: Nash and Stackelberg (payoffs per doctor)")
    print(f"   {'':44s}{'n = 2':>9s}{'n = 10':>9s}")
    cols = []
    for n in (2, 10):
        p_nash = symmetric_nash(n)
        s_star = argmax(lambda s: regulator_payoff(s, n), 0.0, PHI)
        p_stack = symmetric_nash(n, s_star)
        cols.append({
            "Nash: p_i": p_nash,
            "   formula n/(n+1)": n / (n + 1),
            "Nash: J_i": health(p_nash, n),
            "Stackelberg: s*": s_star,
            "   formula": PHI * ((n - 1) / (2 * n) - KAPPA * (n + 1) ** 2 / (2 * n ** 2)),
            "Stackelberg: p_i": p_stack,
            "Stackelberg: J_i (health, no penalty)": health(p_stack, n),
            "Stackelberg: J_i including the penalty": health(p_stack, n) - s_star * p_stack,
            "Stackelberg: J_R / n": regulator_payoff(s_star, n) / n,
            "Nash: J_R / n (s = 0)": regulator_payoff(0.0, n) / n,
            "Gain of the regulator from commitment": (regulator_payoff(s_star, n) - regulator_payoff(0.0, n)) / n,
            "Social optimum: J_i": health(0.5, n),
        })
    for label in cols[0]:
        print(f"   {label:44s}{cols[0][label]:9.3f}{cols[1][label]:9.3f}")
    print(f"\n   Two doctors, totals for both doctors: "
          f"J_R Nash = {regulator_payoff(0.0, 2):.3f}, Stackelberg = "
          f"{regulator_payoff(argmax(lambda s: regulator_payoff(s, 2), 0.0, PHI), 2):.3f}, "
          f"optimum = {2 * health(0.5, 2):.3f}")


def sweep(n_max=20):
    """Nash and Stackelberg outcomes for n = 1, ..., n_max doctors (Figure 4 of the report)."""
    print(f"\n4. From 1 to {n_max} doctors (payoffs per doctor)")
    print(f"   {'n':>3s}{'Nash p':>9s}{'Nash J':>9s}{'s*':>9s}{'Stack p':>9s}{'J_R/n':>9s}{'gain':>9s}")
    worst = 0.0
    for n in range(1, n_max + 1):
        p_nash = symmetric_nash(n)
        s_star = argmax(lambda s: regulator_payoff(s, n), 0.0, PHI)
        p_stack = symmetric_nash(n, s_star)
        j_nash = regulator_payoff(0.0, n) / n
        j_stack = regulator_payoff(s_star, n) / n
        print(f"   {n:3d}{p_nash:9.3f}{j_nash:9.3f}{s_star:9.3f}{p_stack:9.3f}{j_stack:9.3f}{j_stack - j_nash:9.3f}")
        # closed forms used for the figure
        s_formula = PHI * max(0.0, (n - 1) / (2 * n) - KAPPA * (n + 1) ** 2 / (2 * n ** 2))
        p_formula = n / (n + 1) * (1 - s_formula / PHI)
        worst = max(worst, abs(p_nash - n / (n + 1)), abs(s_star - s_formula), abs(p_stack - p_formula))
    print(f"   largest difference between the search and the closed forms: {worst:.1e}")


if __name__ == "__main__":
    main()
    sweep()
