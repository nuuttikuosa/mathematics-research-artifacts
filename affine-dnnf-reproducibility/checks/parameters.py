"""Reproduce the numerical inequalities in the sparse constructions and the
exponent arithmetic in Appendix B. All comparisons use exact fractions.

The script checks coefficients of leading terms. It does not sample a
parity-check matrix or estimate a finite threshold for asymptotic claims.
"""

from fractions import Fraction as F
from math import factorial


ALPHA = F("0.33066")
BETA = F("0.244316")
RHO = F(1, 10**9)
ETA = F(1, 10**5)
C = 10**20


def check(condition, name):
    if not condition:
        raise ArithmeticError(name)


def digits(x, places):
    """Round a nonnegative rational down, keeping trailing zeros."""
    whole, part = divmod(x.numerator * 10**places // x.denominator, 10**places)
    return f"{whole}.{part:0{places}d}"


def ln_bounds(z):
    """Enclose ln(z) using 32 positive terms and a geometric tail."""
    check(1 <= z <= 2, "logarithm range")
    u = (z - 1) / (z + 1)
    low = 2 * sum(u**j / j for j in range(1, 64, 2))
    high = low + 2 * u**65 / (65 * (1 - u**2))
    return low, high


LN2_LOW, LN2_HIGH = ln_bounds(F(2))


def log_bounds(x):
    """Return lower and upper bounds on the base-two logarithm."""
    check(isinstance(x, F) and x > 0, "positive rational required")
    j = x.numerator.bit_length() - x.denominator.bit_length()
    if x < F(2)**j:
        j -= 1
    low, high = ln_bounds(x / F(2)**j)
    return j + low / LN2_HIGH, j + high / LN2_LOW


def entropy(x):
    lo, hi = log_bounds(x)
    clo, chi = log_bounds(1 - x)
    return -x * hi - (1 - x) * chi, -x * lo - (1 - x) * clo


def entropy_constants():
    """Compute a_* and b_* with outward bounds for each subtraction."""
    check(0 < BETA < ALPHA < F(1, 3) and 2 * BETA > ALPHA, "tail directions")
    ratio_lo, ratio_hi = entropy(BETA / ALPHA)
    alpha_lo, alpha_hi = entropy(ALPHA)
    beta_lo, beta_hi = entropy(BETA)
    a_lo, a_hi = ALPHA * (1 - ratio_hi), ALPHA * (1 - ratio_lo)
    b_lo, b_hi = alpha_lo - beta_hi, alpha_hi - beta_lo
    check(F("0.056727658") < a_lo <= a_hi < F("0.056727659"), "a_*")
    check(F("0.113455004") < b_lo <= b_hi < F("0.113455005"), "b_*")
    print(f"a_* in ({digits(a_lo, 12)}, {digits(a_hi + F(1, 10**12), 12)})")
    print(f"b_* in ({digits(b_lo, 12)}, {digits(b_hi + F(1, 10**12), 12)})")
    return a_lo, b_lo, alpha_lo


def sampling_constants():
    # Bound e by summing through 1/5! and majorizing successive tail
    # ratios by 1/7. This suffices for both exponential estimates.
    e_hi = sum(F(1, factorial(i)) for i in range(6)) + F(7, 6 * factorial(6))
    check(e_hi**5 * 3**3 * ETA < 1, "systematic extension tail")
    check(C * RHO**2 >= 100, "rank union bound")

    entries = 1 + 4 + 1 + 12 + 4 * 12 * 8
    check(entries == 402 and (e_hi - 1) * 2 * entries - 2000 < -600, "weight tail")
    coordinates = 4 * 11 + 3 + 48 + 6 + 12
    incidences = 15 * 11 + 3 + 3 + 48 + 6 + 36 + 6
    check((coordinates, incidences) == (113, 267), "helper counts")
    check(3 * (3 * 2000 * C + incidences) + coordinates <= 20000 * C, "length")
    print("Sampling coefficients OK, n_0 <= 113r, W_0 <= 3X_wt + 267r, N <= 20000cr")


def compare(name, gamma, tau, competitor, error_margin, denominator, bounds):
    """Compare the leading coefficients in log_2 H_0 and log_2 S."""
    a_lo, b_lo, alpha_lo = bounds
    check(all((x * 10**7).denominator == 1 for x in (ALPHA, BETA, gamma)), "grid")
    check(4 * RHO < gamma < F(1, 3), "sink and disjointness inequalities")
    check(3 * (gamma + 2) + (1 + gamma) <= 11, "helper lengths")
    # exp(-x) <= 1/(1+x), and ln(1+b) <= b.
    bias_hi = 1 / (1 + 8 * C * ETA * gamma)
    check(bias_hi / LN2_LOW < RHO < 1 - gamma, "bias and injectivity")
    check(2**4 * (F(3, 4) + bias_hi / 2)**12 < 1, "detector union bound")
    selector = a_lo - gamma - 2 * RHO
    error = b_lo - 2 * gamma
    largest = 4 + 3 * RHO
    check(selector > 0, "selector slack")
    check(error > error_margin > largest / denominator, "error power of S")
    if name == "default":
        check(selector > F("0.0000506"), "default selector slack")
    print(f"{name} gamma={digits(gamma, 6)}")
    print(f"  selector slack > {digits(selector, 12)}, error slack > {digits(error, 12)}")
    print(f"  relative error exponent >= 1/{denominator}")

    # Use ell <= k for the target count and ell >= k - xi for the size.
    # nu/r = 0 in I and 1 + gamma in II.
    for model, extra, exponent, loss in zip(("I", "II"), (0, 1 + gamma),
                                            tau, competitor, strict=True):
        target = 3 + 2 * gamma + extra - gamma - 9 * RHO
        size = 3 + extra - gamma + 3 * RHO
        ratio = target / size
        check(0 < size <= largest and ratio > exponent > 1, f"power in {model}")
        check((exponent - 1) / 2 == loss, f"competitor exponent in {model}")
        print(f"  {model} ratio {ratio} > {digits(exponent, 6)}, "
              f"competitor exponent {digits(loss, 7)}")

    # Check the final J_* / B_max comparison both with logarithms and
    # with the simpler lower bound from concavity used in the paper.
    log_hi = log_bounds(F(3, 2))[1]
    split = 4 * ALPHA - 1 - 2 * gamma - RHO
    check(alpha_lo - 2 * gamma - log_hi - RHO > split > largest / 20, "split power")
    print(f"  split slack over (4+3rho)/20 = {digits(split - largest / 20, 11)}")


def entropy_exponent():
    """Check the interpolation and substitutions in the entropy box bound."""
    second = F(4, 9)
    check(second * F(5, 4) - (1 - second) == 0, "cancellation of m")
    # Weighting the averaged bounds gives H(D) >= u/3 - d/27.
    d_cost = 1 + second / 12
    u_gain = 2 + F(1, 3)
    # Replace d by 4u - 6tau, then use u <= v and tau = log(|T|/a) + v.
    u_coeff = u_gain - 4 * d_cost
    tau_coeff = 6 * d_cost
    check(u_coeff == -F(49, 27) and tau_coeff == F(56, 9), "entropy substitution")
    v_coeff = tau_coeff + u_coeff - 2
    power = v_coeff / tau_coeff
    check(power == F(65, 168) and 1 + 1 / tau_coeff == 3 * power, "theta scaling")
    check(1 / power - 1 == F(103, 65), "recompilation exponent")
    print(f"Entropy box exponent {power}, recompilation exponent {1 / power}")


def main():
    bounds = entropy_constants()
    sampling_constants()
    compare("default", F("0.056677"), (F("1.038512"), F("1.028338")),
            (F("0.019256"), F("0.014169")), F("0.000101"), 41000, bounds)
    compare("alternative", F("0.056727"), (F("1.038546"), F("1.028363")),
            (F("0.019273"), F("0.0141815")), F("0.000001"), 5000000, bounds)
    entropy_exponent()


if __name__ == "__main__":
    main()
