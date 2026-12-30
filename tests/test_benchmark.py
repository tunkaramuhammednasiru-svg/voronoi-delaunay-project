
import math
import pytest

from experiments.benchmark import fit_n_log_n_model


def test_fit_n_log_n_model_with_individual_measurements():
    # Synthetic data: T(n) = 0.000001 * n * log2(n)
    c_expected = 0.000001

    measurements = []

    for n in [100, 1000, 10000, 100000]:
        runtime = c_expected * n * math.log2(n)

        measurements.append({
            "n": n,
            "time_seconds": runtime
        })

    c, r_squared = fit_n_log_n_model(measurements)

    assert c == pytest.approx(c_expected)
    assert r_squared == pytest.approx(1.0)


def test_fit_n_log_n_model_with_summary_measurements():
    c_expected = 0.000002

    measurements = []

    for n in [100, 1000, 10000, 100000]:
        runtime = c_expected * n * math.log2(n)

        measurements.append({
            "n": n,
            "mean_seconds": runtime
        })

    c, r_squared = fit_n_log_n_model(measurements)

    assert c == pytest.approx(c_expected)
    assert r_squared == pytest.approx(1.0)


def test_fit_n_log_n_model_rejects_empty_data():
    with pytest.raises(ValueError):
        fit_n_log_n_model([])


def test_fit_n_log_n_model_rejects_invalid_input_size():
    measurements = [
        {"n": 1, "time_seconds": 0.01}
    ]

    with pytest.raises(ValueError):
        fit_n_log_n_model(measurements)
