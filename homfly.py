#!/usr/bin/sage
"""
Fast local-monomial specialization search for an F-polynomial.

A rule has the form

    local_type -> (sign, a_degree, q_degree)

and means

    y_j -> sign * a^a_degree * q^q_degree

whenever segment j has that local type.

The search compares results up to multiplication by +/- a^r q^s.
"""

from collections import Counter, defaultdict
from itertools import product

from sage.all import LaurentPolynomialRing, QQ, ZZ

DEFAULT_ALEXANDER_PROFILE = {
    "UO": (-1, 1),
    "OU": (-1, -1),
    "same": (-1, 0),
    "UU": (-1, 0),
    "OO": (-1, 0),
}


# ------------------------------------------------------------------
# Local segment types
# ------------------------------------------------------------------

def homfly_polynomial(K, normalization="aq"):
    """Return Sage's HOMFLY-PT polynomial in the selected normalization."""
    L = K.sage_link()

    if normalization in ("lm", "vz"):
        return L.homfly_polynomial(normalization=normalization)

    if normalization == "aq":
        P = L.homfly_polynomial(
            var1="a",
            var2="z",
            normalization="az"
        )

        R = LaurentPolynomialRing(QQ, names=("a", "q"))
        a, q = R.gens()

        return P(a, q - q**(-1))

    raise ValueError("Use 'lm', 'vz', or 'aq'.")


homflypt = homfly_polynomial


def segment_specialization_types(types, merge_same=True):
    """
    Convert the output of segment_crossing_types(K) into local labels.

    merge_same=True:
        UU, OO -> "same"

    merge_same=False:
        retain all four labels UU, UO, OU, OO.
    """
    letter = {-1: "U", 1: "O"}
    result = {}

    for segment, data in types.items():
        endpoint_type = (
            letter[data["from"]]
            + letter[data["to"]]
        )

        if merge_same and endpoint_type in ("UU", "OO"):
            endpoint_type = "same"

        result[segment] = endpoint_type

    return result


# ------------------------------------------------------------------
# Sparse polynomial conversion and normalization
# ------------------------------------------------------------------

def sparse_f_terms(F):
    """
    Convert a Sage multivariable F-polynomial to

        ((exponent_vector, coefficient), ...).

    Call this once before searching many rules.
    """
    terms = []

    for exponent_vector, coefficient in F.dict().items():
        coefficient = ZZ(coefficient)

        if coefficient != 0:
            terms.append((
                tuple(int(e) for e in exponent_vector),
                coefficient
            ))

    return tuple(terms)


def sparse_bivariate_terms(poly):
    """
    Convert a two-variable Sage polynomial or Laurent polynomial to

        {(a_degree, q_degree): coefficient}.
    """
    if poly.parent().ngens() != 2:
        raise ValueError(
            "Expected a polynomial in exactly two variables."
        )

    result = {}

    for exponent_vector, coefficient in poly.dict().items():
        degree = tuple(int(e) for e in exponent_vector)

        if len(degree) != 2:
            raise ValueError(
                f"Expected a bidegree, got {degree}."
            )

        coefficient = ZZ(coefficient)

        if coefficient != 0:
            result[degree] = coefficient

    return result


def clean_sparse_polynomial(poly):
    return {
        tuple(int(e) for e in degree): ZZ(coefficient)
        for degree, coefficient in poly.items()
        if coefficient != 0
    }


def normalize_bivariate_sparse(poly):
    """
    Normalize up to multiplication by +/- a^r q^s.
    """
    poly = clean_sparse_polynomial(poly)

    if not poly:
        return {}

    minimum_a = min(degree[0] for degree in poly)
    minimum_q = min(degree[1] for degree in poly)

    normalized = {
        (
            degree[0] - minimum_a,
            degree[1] - minimum_q
        ): coefficient
        for degree, coefficient in poly.items()
    }

    first_degree = min(normalized)

    if normalized[first_degree] < 0:
        normalized = {
            degree: -coefficient
            for degree, coefficient in normalized.items()
        }

    return dict(sorted(normalized.items()))


def normalize_bivariate_sparse_mod(poly, modulus):
    reduced = {
        degree: int(coefficient) % modulus
        for degree, coefficient in poly.items()
        if int(coefficient) % modulus != 0
    }

    if not reduced:
        return {}

    minimum_a = min(degree[0] for degree in reduced)
    minimum_q = min(degree[1] for degree in reduced)

    return {
        (
            degree[0] - minimum_a,
            degree[1] - minimum_q
        ): coefficient
        for degree, coefficient in reduced.items()
    }


def equal_up_to_sign_mod(left, right, modulus):
    left = normalize_bivariate_sparse_mod(left, modulus)
    right = normalize_bivariate_sparse_mod(right, modulus)

    if left == right:
        return True

    negative_right = {
        degree: (-coefficient) % modulus
        for degree, coefficient in right.items()
    }

    return left == negative_right


def sparse_to_laurent_polynomial(
    sparse,
    variable_names=("a", "q")
):
    """
    Convert {(a_degree,q_degree): coefficient} back to Sage.
    """
    L = LaurentPolynomialRing(
        ZZ,
        2,
        names=variable_names
    )

    a, q = L.gens()
    result = L.zero()

    for (a_degree, q_degree), coefficient in sparse.items():
        result += (
            coefficient
            * a**a_degree
            * q**q_degree
        )

    return result


# ------------------------------------------------------------------
# Rule validation and generation
# ------------------------------------------------------------------

def validate_segment_types(segment_types, number_of_variables):
    expected = set(range(number_of_variables))

    if set(segment_types) != expected:
        raise ValueError(
            "segment_types must have exactly the keys "
            f"0, ..., {number_of_variables - 1}."
        )

    return True


def validate_local_rule(rule, required_types):
    missing = set(required_types) - set(rule)

    if missing:
        raise ValueError(
            f"The rule is missing local types {sorted(missing)}."
        )

    for local_type in required_types:
        weight = rule[local_type]

        if len(weight) != 3:
            raise ValueError(
                f"Weight for {local_type!r} must be "
                "(sign, a_degree, q_degree)."
            )

        sign, a_degree, q_degree = weight

        if sign not in (-1, 1):
            raise ValueError(
                f"Invalid sign {sign} for {local_type!r}."
            )

        try:
            ZZ(a_degree)
            ZZ(q_degree)
        except (TypeError, ValueError):
            raise TypeError(
                f"Degrees for {local_type!r} must be integers."
            )

    return True


def alexander_compatible_rule(
    rule,
    collapse,
    alexander_profile=DEFAULT_ALEXANDER_PROFILE
):
    """
    collapse=(r,s) means a -> t^r and q -> t^s.

    Thus sign*a^A*q^Q becomes sign*t^(r*A+s*Q).
    """
    r, s = collapse

    for local_type, weight in rule.items():
        if local_type not in alexander_profile:
            raise ValueError(
                f"No Alexander target for {local_type!r}."
            )

        sign, a_degree, q_degree = weight
        expected_sign, expected_degree = (
            alexander_profile[local_type]
        )

        if sign != expected_sign:
            return False

        if (
            r * a_degree + s * q_degree
            != expected_degree
        ):
            return False

    return True


def allowed_weights_for_type(
    local_type,
    exponent_values,
    signs=(-1, 1),
    collapse=None,
    alexander_profile=DEFAULT_ALEXANDER_PROFILE
):
    values = []

    for sign, a_degree, q_degree in product(
        signs,
        exponent_values,
        exponent_values
    ):
        weight = (
            int(sign),
            int(a_degree),
            int(q_degree)
        )

        if collapse is not None:
            expected_sign, expected_degree = (
                alexander_profile[local_type]
            )
            r, s = collapse

            if sign != expected_sign:
                continue

            if (
                r * a_degree + s * q_degree
                != expected_degree
            ):
                continue

        values.append(weight)

    return tuple(values)


def generate_local_rules(
    local_types,
    exponent_values=range(-3, 4),
    signs=(-1, 1),
    collapse=None,
    alexander_profile=DEFAULT_ALEXANDER_PROFILE
):
    """
    Lazily generate local monomial rules.

    Supplying collapse filters impossible candidates before an
    F-polynomial is evaluated.
    """
    local_types = tuple(sorted(set(local_types)))
    exponent_values = tuple(exponent_values)
    signs = tuple(signs)

    possibilities = {
        local_type: allowed_weights_for_type(
            local_type,
            exponent_values,
            signs=signs,
            collapse=collapse,
            alexander_profile=alexander_profile
        )
        for local_type in local_types
    }

    for local_type, values in possibilities.items():
        if not values:
            raise ValueError(
                f"No weights remain for {local_type!r}."
            )

    for weights in product(
        *(possibilities[t] for t in local_types)
    ):
        yield dict(zip(local_types, weights))


def local_rule_search_space_size(
    local_types,
    exponent_values=range(-3, 4),
    signs=(-1, 1),
    collapse=None,
    alexander_profile=DEFAULT_ALEXANDER_PROFILE
):
    exponent_values = tuple(exponent_values)
    signs = tuple(signs)
    total = 1

    for local_type in sorted(set(local_types)):
        total *= len(allowed_weights_for_type(
            local_type,
            exponent_values,
            signs=signs,
            collapse=collapse,
            alexander_profile=alexander_profile
        ))

    return total


# ------------------------------------------------------------------
# Fast specialization
# ------------------------------------------------------------------

def segment_weight_arrays(segment_types, rule):
    number_of_variables = len(segment_types)

    validate_segment_types(
        segment_types,
        number_of_variables
    )

    required_types = set(segment_types.values())
    validate_local_rule(rule, required_types)

    signs = []
    a_degrees = []
    q_degrees = []

    for segment in range(number_of_variables):
        sign, a_degree, q_degree = (
            rule[segment_types[segment]]
        )

        signs.append(int(sign))
        a_degrees.append(int(a_degree))
        q_degrees.append(int(q_degree))

    return (
        tuple(signs),
        tuple(a_degrees),
        tuple(q_degrees)
    )


def project_f_support(f_terms, segment_types, rule):
    """
    Project exponent vectors to (a,q)-degrees while ignoring
    coefficients and possible cancellation.
    """
    _, a_weights, q_weights = segment_weight_arrays(
        segment_types,
        rule
    )

    support = set()

    for exponent_vector, _ in f_terms:
        a_degree = sum(
            exponent * weight
            for exponent, weight
            in zip(exponent_vector, a_weights)
        )

        q_degree = sum(
            exponent * weight
            for exponent, weight
            in zip(exponent_vector, q_weights)
        )

        support.add((a_degree, q_degree))

    return support


def specialize_f_terms(
    f_terms,
    segment_types,
    rule,
    modulus=None
):
    """
    Specialize using integer dot products rather than symbolic
    substitution.

    modulus=None gives exact integer coefficients.
    modulus=p computes coefficients modulo p.
    """
    signs, a_weights, q_weights = segment_weight_arrays(
        segment_types,
        rule
    )

    negative_segments = tuple(
        index
        for index, sign in enumerate(signs)
        if sign == -1
    )

    result = defaultdict(int)

    for exponent_vector, coefficient in f_terms:
        a_degree = sum(
            exponent * weight
            for exponent, weight
            in zip(exponent_vector, a_weights)
        )

        q_degree = sum(
            exponent * weight
            for exponent, weight
            in zip(exponent_vector, q_weights)
        )

        parity = sum(
            exponent_vector[index]
            for index in negative_segments
        ) % 2

        specialized_coefficient = (
            -coefficient if parity else coefficient
        )

        degree = (a_degree, q_degree)

        if modulus is None:
            result[degree] += specialized_coefficient
        else:
            result[degree] = (
                result[degree]
                + int(specialized_coefficient)
            ) % modulus

    if modulus is None:
        return {
            degree: ZZ(coefficient)
            for degree, coefficient in result.items()
            if coefficient != 0
        }

    return {
        degree: coefficient
        for degree, coefficient in result.items()
        if coefficient % modulus != 0
    }


# ------------------------------------------------------------------
# Rejection levels
# ------------------------------------------------------------------

def support_width(support):
    if not support:
        return None

    a_degrees = [degree[0] for degree in support]
    q_degrees = [degree[1] for degree in support]

    return (
        max(a_degrees) - min(a_degrees),
        max(q_degrees) - min(q_degrees)
    )


def support_contains_a_translate(
    container_support,
    target_support
):
    """
    Safe rejection test.

    Cancellation can delete projected support points, but cannot
    create new ones. Hence some translate of the target support must
    be contained in the raw projected support.
    """
    container_support = set(container_support)
    target_support = set(target_support)

    if len(container_support) < len(target_support):
        return False

    if not target_support:
        return not container_support

    target_anchor = min(target_support)

    for container_anchor in container_support:
        shift_a = (
            container_anchor[0] - target_anchor[0]
        )
        shift_q = (
            container_anchor[1] - target_anchor[1]
        )

        translated_target = {
            (
                degree[0] + shift_a,
                degree[1] + shift_q
            )
            for degree in target_support
        }

        if translated_target <= container_support:
            return True

    return False


def prepare_specialization_case(
    name,
    F,
    segment_types,
    target
):
    """
    Precompute everything independent of the candidate rule.

    target may be either:
      * a Sage two-variable polynomial/Laurent polynomial, or
      * {(a_degree,q_degree): coefficient}.
    """
    number_of_variables = F.parent().ngens()

    validate_segment_types(
        segment_types,
        number_of_variables
    )

    target_sparse = (
        clean_sparse_polynomial(target)
        if isinstance(target, dict)
        else sparse_bivariate_terms(target)
    )

    if not target_sparse:
        raise ValueError("The target polynomial is zero.")

    return {
        "name": name,
        "f_terms": sparse_f_terms(F),
        "segment_types": dict(segment_types),
        "local_types": set(segment_types.values()),
        "target": target_sparse,
        "target_normalized": normalize_bivariate_sparse(
            target_sparse
        ),
        "target_support": set(target_sparse),
        "target_width": support_width(target_sparse),
    }


def reject_specialization_rule(
    case,
    rule,
    collapse=None,
    alexander_profile=DEFAULT_ALEXANDER_PROFILE,
    modular_primes=(1000003, 1000033),
    return_polynomial=False
):
    """
    Rejection order:

      1. Alexander compatibility
      2. Projected degree width
      3. Raw projected support
      4. Modular coefficients
      5. Exact coefficients
    """
    report = {
        "case": case["name"],
        "passed": False,
        "stage": None,
        "reason": None,
    }

    if (
        collapse is not None
        and not alexander_compatible_rule(
            rule,
            collapse,
            alexander_profile
        )
    ):
        report["stage"] = "alexander"
        report["reason"] = (
            "The rule does not collapse to the required "
            "Alexander weights."
        )
        return report

    raw_support = project_f_support(
        case["f_terms"],
        case["segment_types"],
        rule
    )

    raw_width = support_width(raw_support)
    target_width = case["target_width"]

    if raw_width is None:
        report["stage"] = "width"
        report["reason"] = "The projected support is empty."
        return report

    # Safe direction only: cancellation can shrink width, but it
    # cannot make the result wider than its raw projected support.
    if (
        raw_width[0] < target_width[0]
        or raw_width[1] < target_width[1]
    ):
        report["stage"] = "width"
        report["reason"] = (
            f"Raw width {raw_width} is too small for "
            f"target width {target_width}."
        )
        return report

    if not support_contains_a_translate(
        raw_support,
        case["target_support"]
    ):
        report["stage"] = "support"
        report["reason"] = (
            "No translate of the target support lies inside "
            "the raw projected support."
        )
        return report

    for modulus in modular_primes:
        candidate_mod = specialize_f_terms(
            case["f_terms"],
            case["segment_types"],
            rule,
            modulus=modulus
        )

        target_mod = {
            degree: int(coefficient) % modulus
            for degree, coefficient
            in case["target"].items()
        }

        if not equal_up_to_sign_mod(
            candidate_mod,
            target_mod,
            modulus
        ):
            report["stage"] = "modular"
            report["reason"] = (
                f"Coefficient comparison failed modulo "
                f"{modulus}."
            )
            report["modulus"] = modulus
            return report

    candidate = specialize_f_terms(
        case["f_terms"],
        case["segment_types"],
        rule
    )

    candidate_normalized = normalize_bivariate_sparse(
        candidate
    )

    if candidate_normalized != case["target_normalized"]:
        report["stage"] = "exact"
        report["reason"] = (
            "The exact normalized coefficients do not match."
        )

        if return_polynomial:
            report["polynomial"] = candidate
            report["normalized_polynomial"] = (
                candidate_normalized
            )

        return report

    report["passed"] = True
    report["stage"] = "passed"
    report["reason"] = "All rejection levels passed."

    if return_polynomial:
        report["polynomial"] = candidate
        report["normalized_polynomial"] = (
            candidate_normalized
        )

    return report


# ------------------------------------------------------------------
# Search across one or more knots / distinguished segments
# ------------------------------------------------------------------

def search_local_specializations(
    cases,
    exponent_values=range(-3, 4),
    signs=(-1, 1),
    collapse=None,
    alexander_profile=DEFAULT_ALEXANDER_PROFILE,
    modular_primes=(1000003, 1000033),
    max_survivors=None,
    progress_every=None
):
    """
    Search for one universal rule across all supplied cases.

    Put smaller/easier knots in cases first conceptually; the function
    also orders them by number of F-polynomial terms.
    """
    if not cases:
        raise ValueError("At least one case is required.")

    exponent_values = tuple(exponent_values)
    signs = tuple(signs)
    modular_primes = tuple(modular_primes)
    cases = sorted(
        cases,
        key=lambda case: len(case["f_terms"])
    )

    local_types = set().union(
        *(case["local_types"] for case in cases)
    )

    total_candidates = local_rule_search_space_size(
        local_types,
        exponent_values=exponent_values,
        signs=signs,
        collapse=collapse,
        alexander_profile=alexander_profile
    )

    rejection_counts = Counter()
    survivors = []
    tested = 0

    rules = generate_local_rules(
        local_types,
        exponent_values=exponent_values,
        signs=signs,
        collapse=collapse,
        alexander_profile=alexander_profile
    )

    for tested, rule in enumerate(rules, start=1):
        passed_every_case = True

        for case in cases:
            report = reject_specialization_rule(
                case,
                rule,
                collapse=collapse,
                alexander_profile=alexander_profile,
                modular_primes=modular_primes
            )

            if not report["passed"]:
                rejection_counts[
                    (case["name"], report["stage"])
                ] += 1

                passed_every_case = False
                break

        if passed_every_case:
            survivors.append(rule)

            if (
                max_survivors is not None
                and len(survivors) >= max_survivors
            ):
                break

        if (
            progress_every is not None
            and tested % progress_every == 0
        ):
            print(
                f"Tested {tested}/{total_candidates}; "
                f"survivors: {len(survivors)}"
            )

    return {
        "tested": tested,
        "total_candidates": total_candidates,
        "survivors": survivors,
        "rejection_counts": dict(rejection_counts),
        "case_order": [case["name"] for case in cases],
    }


def print_specialization_search_summary(result):
    print(
        f"Tested {result['tested']} of "
        f"{result['total_candidates']} candidates."
    )
    print(f"Survivors: {len(result['survivors'])}")
    print(f"Case order: {result['case_order']}")

    print("\nRejections:")
    for key, count in sorted(
        result["rejection_counts"].items()
    ):
        case_name, stage = key
        print(
            f"  {case_name:20s} {stage:10s} {count}"
        )

    if result["survivors"]:
        print("\nSurviving rules:")
        for rule in result["survivors"]:
            print(rule)
