import itertools

import numpy as np
import pytest

from micrompn import (
    ptEst_MPN,
    ptEstAdj_MPN,
    logL_MPN,
    logLR_MPN,
    logLRroot_MPN,
    jarvisCI_MPN,
    likeRatioCI_MPN,
    rarity_MPN,
    isMissing,
    checkInputs_mpn,
    mpn,
)

def test_ptEst_MPN():
    # Test case 1: All negative tubes
    positive = np.array([0, 0, 0])
    tubes = np.array([10, 10, 10])
    amount = np.array([0.1, 0.01, 0.001])
    assert ptEst_MPN(positive, tubes, amount) == 0

    # Test case 2: All positive tubes
    positive = np.array([10, 10, 10])
    tubes = np.array([10, 10, 10])
    amount = np.array([0.1, 0.01, 0.001])
    assert ptEst_MPN(positive, tubes, amount) == float('inf')

    # Test case 3: General case
    positive = np.array([10, 5, 1])
    tubes = np.array([10, 10, 10])
    amount = np.array([0.1, 0.01, 0.001])
    expected_result = 74.22876396932874
    assert expected_result == pytest.approx(ptEst_MPN(positive, tubes, amount))

def test_ptEstAdj_MPN():
    MPN = 74.22876396932874
    positive = np.array([10, 5, 1])
    tubes = np.array([10, 10, 10])
    amount = np.array([0.1, 0.01, 0.001])
    expected_result = 67.92847966627644

    result = ptEstAdj_MPN(MPN, positive, tubes, amount)

    assert isinstance(result, float)
    assert np.isfinite(result)
    assert np.isclose(result, expected_result)

def test_logL_MPN():
    lambda_ = 74.22876396932874
    positive = np.array([10, 5, 1])
    tubes = np.array([10, 10, 10])
    amount = np.array([0.1, 0.01, 0.001])
    expected_result = -10.254505611153164

    result = logL_MPN(lambda_, positive, tubes, amount)

    assert isinstance(result, float)
    assert np.isclose(result, expected_result)

def test_logLR_MPN():
    lambda_ = 74.22876396932874
    lambda_hat = 73.0
    positive = np.array([10, 5, 1])
    tubes = np.array([10, 10, 10])
    amount = np.array([0.1, 0.01, 0.001])
    expected_result = -0.001695304319877522

    result = logLR_MPN(lambda_, lambda_hat, positive, tubes, amount)

    assert isinstance(result, float)
    assert np.isclose(result, expected_result)

def test_logLRroot_MPN():
    lambda_ = 74.22876396932874
    lambda_hat = 73.0
    positive = np.array([10, 5, 1])
    tubes = np.array([10, 10, 10])
    amount = np.array([0.1, 0.01, 0.001])
    crit_val = 0.95
    expected_result = -0.9516953043198775

    result = logLRroot_MPN(lambda_, lambda_hat, positive, tubes, amount, crit_val)

    assert isinstance(result, float)
    assert np.isclose(result, expected_result)

def test_jarvisCI_MPN():
    MPN = 74.22876396932874
    positive = np.array([10, 5, 1])
    tubes = np.array([10, 10, 10])
    amount = np.array([0.1, 0.01, 0.001])
    conf_level = 0.95

    expected_output = {
        'variance': 902.4173735493894,
        'var_logMPN': 0.1637808007299598,
        'LB': 33.58089913036114,
        'UB': 164.07867398144504
    }

    result = jarvisCI_MPN(MPN, positive, tubes, amount, conf_level)

    assert isinstance(result, dict)
    assert result == pytest.approx(expected_output, rel=1e-12)

def test_likeRatioCI_MPN():
    MPN = 74.22876396932874
    positive = np.array([10, 5, 1])
    tubes = np.array([10, 10, 10])
    amount = np.array([0.1, 0.01, 0.001])
    conf_level = 0.95

    expected_output = {
        'LB': 32.43393676359959,
        'UB': 152.3661892483937
    }

    result = likeRatioCI_MPN(MPN, positive, tubes, amount, conf_level)

    assert isinstance(result, dict)
    assert np.isclose(result['LB'], expected_output["LB"])
    assert np.isclose(result['UB'], expected_output["UB"])

def test_rarity_MPN():
    MPN = 74.22876396932874
    positive = np.array([10, 5, 1])
    tubes = np.array([10, 10, 10])
    amount = np.array([0.1, 0.01, 0.001])

    expected_output = 0.7705316827363445

    result = rarity_MPN(MPN, positive, tubes, amount)

    assert isinstance(result, float)
    assert np.isclose(result, expected_output)

def test_isMissing():
    x1 = [1, 2, 3, float('nan'), 5]
    x2 = [1, 2, 3, float('inf'), 5]
    x3 = np.array([1, 2, 3, np.inf, 5])

    expected_output1 = True
    expected_output2 = True
    expected_output3 = True

    result1 = isMissing(x1)
    result2 = isMissing(x2)
    result3 = isMissing(x3)

    assert isinstance(result1, bool)
    assert isinstance(result2, bool)
    assert isinstance(result3, bool)
    assert result1 == expected_output1
    assert result2 == expected_output2
    assert result3 == expected_output3

def test_checkInputs_mpn():
    positive = [1, 3, 5, 0, 2]
    tubes = [5, 5, 5, 5, 5]
    amount = [1, 0.1, 0.01, 0.001, 0.0001]
    conf_level = 0.95

    # No exception should be raised for valid inputs
    checkInputs_mpn(positive, tubes, amount, conf_level)

    # Test cases for raising exceptions
    with pytest.raises(ValueError, match="positive, tubes, and amount must be the same length"):
        checkInputs_mpn(positive + [1], tubes, amount, conf_level)
    with pytest.raises(ValueError, match="'positive', 'tubes', and 'amount' cannot have missing values"):
        checkInputs_mpn([1, 3, 5, 0, float('nan')], tubes, amount, conf_level)
    with pytest.raises(TypeError, match="must be real number, not str"):
        checkInputs_mpn(positive, tubes, [1, 0.1, 0.01, 0.001, "abc"], conf_level)
    with pytest.raises(ValueError, match="'tubes' must contain positive whole numbers"):
        checkInputs_mpn(positive, [-1, 3, 5, 0, 2], amount, conf_level)
    with pytest.raises(ValueError, match="'positive' must contain non-negative whole numbers"):
        checkInputs_mpn([-1, 3, 5, 0, 2], tubes, amount, conf_level)
    with pytest.raises(ValueError, match="'amount' must contain positive values"):
        checkInputs_mpn(positive, tubes, [1, 0.1, -0.01, 0.001, 0.0001], conf_level)
    with pytest.raises(ValueError, match="'amount' must be in descending order"):
        checkInputs_mpn(positive, tubes, [1, 0.1, 0.01, 0.1, 0.0001], conf_level)
    with pytest.raises(ValueError, match="'conf_level' must be a float"):
        checkInputs_mpn(positive, tubes, amount, "0.95")
    for bad_level in (-0.5, 1.5, 0.0, 1.0):
        with pytest.raises(ValueError, match="'conf_level' must be between 0 & 1"):
            checkInputs_mpn(positive, tubes, amount, bad_level)
    with pytest.raises(ValueError, match="more positive tubes than possible"):
        checkInputs_mpn([1, 6, 5, 0, 2], tubes, amount, conf_level)


def test_mpn():
    positive = [10, 5, 1]
    tubes = [10, 10, 10]
    amount = [0.1, 0.01, 0.001]
    conf_level = 0.95
    CI_method = "Jarvis"

    expected_output = {'MPN': 74.22876396932874, 'MPN_adj': 67.92847966627644, 'variance': 902.4173735493894, 'var_log': 0.1637808007299598, 'conf_level': 0.95, 'CI_method': 'Jarvis', 'LB': 33.58089913036114, 'UB': 164.07867398144504, 'RI': 0.7705316827363445}


    result = mpn(positive, tubes, amount, conf_level, CI_method)

    assert isinstance(result, dict)
    assert len(result) == len(expected_output)
    assert np.isclose(result["MPN"], expected_output["MPN"])
    assert np.isclose(result["MPN_adj"], expected_output["MPN_adj"])
    assert np.isclose(result["variance"], expected_output["variance"])
    assert np.isclose(result["var_log"], expected_output["var_log"])
    assert np.isclose(result["conf_level"], expected_output["conf_level"])
    assert result["CI_method"] == expected_output["CI_method"]
    assert np.isclose(result["LB"], expected_output["LB"])
    assert np.isclose(result["UB"], expected_output["UB"])
    assert np.isclose(result["RI"], expected_output["RI"])

    CI_method = "LR"
    expected_output =  {'MPN': 74.22876396932874, 'MPN_adj': 67.92847966627644, 'variance': None, 'var_log': None, 'conf_level': 0.95, 'CI_method': 'LR', 'LB': 32.43393676359959, 'UB': 152.3661892483937, 'RI': 0.7705316827363445}

    result = mpn(positive, tubes, amount, conf_level, CI_method)

    assert isinstance(result, dict)
    assert len(result) == len(expected_output)
    assert np.isclose(result["MPN"], expected_output["MPN"])
    assert np.isclose(result["MPN_adj"], expected_output["MPN_adj"])
    assert result["variance"] is None
    assert result["var_log"] is None
    assert np.isclose(result["conf_level"], expected_output["conf_level"])
    assert result["CI_method"] == expected_output["CI_method"]
    assert np.isclose(result["LB"], expected_output["LB"])
    assert np.isclose(result["UB"], expected_output["UB"])
    assert np.isclose(result["RI"], expected_output["RI"])


# --- regression tests for numerical and validation fixes ---------------------

def test_mpn_all_positive_has_finite_lower_bound():
    # Used to raise TypeError (float maxiter) in scipy's root finder.
    result = mpn([8, 8, 8], [8, 8, 8], [1, 0.1, 0.01])
    assert result["MPN"] == float("inf")
    assert np.isnan(result["MPN_adj"])
    assert np.isfinite(result["LB"]) and result["LB"] > 0
    assert result["UB"] == float("inf")
    assert result["RI"] == 1


def test_mpn_all_negative():
    result = mpn([0, 0, 0], [8, 8, 8], [1, 0.1, 0.01])
    assert result["MPN"] == 0
    assert result["MPN_adj"] == 0
    assert result["LB"] == 0
    assert result["UB"] > 0


@pytest.mark.parametrize("method", ["Jarvis", "LR"])
@pytest.mark.parametrize("scale", [1e-14, 1e-9, 1.0, 1e3])
def test_mpn_scales_inversely_with_amount(method, scale):
    # Multiplying every amount by `scale` divides the density by `scale`. With the
    # naive 1 - exp(-x) this broke for tiny amounts (answer pinned at the 1e-4 bound).
    positive, tubes, amount = [8, 5, 1], [8, 8, 8], np.array([1, 0.1, 0.01])
    base = mpn(positive, tubes, amount, CI_method=method)
    scaled = mpn(positive, tubes, amount * scale, CI_method=method)
    for key in ("MPN", "MPN_adj", "LB", "UB"):
        assert scaled[key] * scale == pytest.approx(base[key], rel=1e-6), key
    assert scaled["RI"] == pytest.approx(base["RI"], rel=1e-6)


def test_ptEst_MPN_solves_the_score_equation():
    positive, tubes, amount = np.array([10, 5, 1]), np.array([10, 10, 10]), np.array([0.1, 0.01, 0.001])
    est = ptEst_MPN(positive, tubes, amount)
    score = np.sum(positive * amount / -np.expm1(-est * amount)) - np.sum(tubes * amount)
    assert score == pytest.approx(0, abs=1e-6)


@pytest.mark.parametrize("tube_count", [2, 3, 4])
def test_confidence_intervals_bracket_the_estimate_for_every_outcome(tube_count):
    # Used to raise ValueError for LR intervals with e.g. positives [2, 0, 0] of 2 tubes.
    amount = [1, 0.1, 0.01]
    for positive in itertools.product(range(tube_count + 1), repeat=3):
        positive = list(positive)
        for method in ("Jarvis", "LR"):
            result = mpn(positive, [tube_count] * 3, amount, CI_method=method)
            assert result["LB"] <= result["MPN"] <= result["UB"], (positive, method)
            assert 0 <= result["RI"] <= 1


def test_likeRatioCI_MPN_upper_bound_beyond_five_times_the_estimate():
    positive, tubes, amount = np.array([2, 0, 0]), np.array([2, 2, 2]), np.array([1, 0.1, 0.01])
    est = ptEst_MPN(positive, tubes, amount)
    bounds = likeRatioCI_MPN(est, positive, tubes, amount, 0.95)
    assert bounds["UB"] > 5 * est
    assert 0 < bounds["LB"] < est


def test_mpn_rejects_unknown_ci_method():
    with pytest.raises(ValueError, match="'CI_method' must be"):
        mpn([5, 2, 0], [8, 8, 8], [1, 0.1, 0.01], 0.95, "bad")


def test_mpn_accepts_numpy_and_list_input():
    as_list = mpn([5, 2, 0], [8, 8, 8], [1, 0.1, 0.01])
    as_array = mpn(np.array([5, 2, 0]), np.array([8, 8, 8]), np.array([1, 0.1, 0.01]))
    assert as_list["MPN"] == pytest.approx(as_array["MPN"])


def test_checkInputs_mpn_single_dilution():
    checkInputs_mpn([1], [4], [0.1], 0.95)


def test_ptEstAdj_MPN_special_cases():
    positive, tubes, amount = np.array([0, 0]), np.array([4, 4]), np.array([1.0, 0.1])
    assert ptEstAdj_MPN(0, positive, tubes, amount) == 0
    assert np.isnan(ptEstAdj_MPN(float("inf"), positive, tubes, amount))


def test_rarity_MPN_extremes():
    amount = np.array([1.0, 0.1])
    assert rarity_MPN(0, np.array([0, 0]), np.array([4, 4]), amount) == 1
    assert rarity_MPN(float("inf"), np.array([4, 4]), np.array([4, 4]), amount) == 1


def test_rarity_MPN_log_space_no_underflow_on_large_design():
    positive = np.array([371] * 6 + [13] * 6)
    tubes = np.full(12, 384)
    amount = np.array([2.0 ** -i for i in range(12)])
    est = ptEst_MPN(positive, tubes, amount)
    ri = rarity_MPN(est, positive, tubes, amount)
    assert ri > 0.0
    assert np.isfinite(ri)
    assert ri == pytest.approx(7.171006e-317, rel=1e-4)


def test_ptEstAdj_MPN_tiny_amount_scale_invariance():
    positive = np.array([8, 5, 1])
    tubes = np.array([8, 8, 8])
    amount = np.array([1.0, 0.1, 0.01])
    base = mpn(positive, tubes, amount)
    scale = 1e-120
    scaled = mpn(positive, tubes, amount * scale)
    assert np.isfinite(scaled["MPN_adj"])
    assert scaled["MPN_adj"] * scale == pytest.approx(base["MPN_adj"], rel=1e-10)
    assert scaled["MPN"] * scale == pytest.approx(base["MPN"], rel=1e-10)


def test_ptEst_MPN_handles_very_large_tube_counts():
    positive = np.array([1, 0])
    tubes = np.array([10**9, 1])
    amount = np.array([1.0, 0.1])
    est = ptEst_MPN(positive, tubes, amount)
    score = np.sum(positive * amount / -np.expm1(-est * amount)) - np.sum(tubes * amount)
    assert np.isfinite(est) and est > 0
    assert abs(score) / np.sum(tubes * amount) < 1e-10


