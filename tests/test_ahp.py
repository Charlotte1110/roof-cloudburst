import numpy as np
import pytest

from roofsim.ahp import CLIMATE_MATRICES, ahp_weights


@pytest.mark.parametrize("name", CLIMATE_MATRICES)
def test_weights_sum_to_one_and_are_consistent(name):
    w, _, cr = ahp_weights(CLIMATE_MATRICES[name])
    assert w.sum() == pytest.approx(1.0)
    assert cr < 0.1


def test_first_case_matches_paper():
    w, lam, _ = ahp_weights(CLIMATE_MATRICES["dry (<400 mm/yr), subtropical"])
    assert w == pytest.approx([0.1634, 0.5396, 0.2970], abs=1e-4)
    assert lam == pytest.approx(3.0092, abs=1e-4)


def test_perfectly_consistent_matrix():
    w, lam, cr = ahp_weights([[1, 2, 4], [1/2, 1, 2], [1/4, 1/2, 1]])
    assert w == pytest.approx(np.array([4, 2, 1]) / 7)
    assert lam == pytest.approx(3.0)
    assert cr == pytest.approx(0.0, abs=1e-12)
