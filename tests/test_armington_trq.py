import matplotlib

matplotlib.use("Agg")

import numpy as np
import pytest
from scipy.integrate import quad

from armington_trq import ArmingtonTRQ, PathMCP
from main import LABELS, PAPER, SCENARIOS, run_scenario

NO_QUOTA = (0, 0, 0)

SIX_REGIONS = dict(
    regions=("dom", "a", "b", "c", "d", "e"),
    v0=(50, 15, 12, 10, 8, 5),
    eps=(1, 10, 10, 10, 5, 10),
    t0=(0, 0.1, 0.1, 0.1, 0.1, 0.1),
    qbar=(0, 8, 12, 11, 4, 0),
    t_in=(0, 0.1, 0.1, 0.1, 0.05, 0.1),
    t_out=(0, 0.5, 0.15, 0.4, 0.6, 0.1),
)


def assert_equilibrium(model):
    """Markets clear and each quota satisfies its complementarity condition."""
    assert model.info["status"] == "converged"
    out = model.vars_out
    np.testing.assert_allclose(out["qd"], out["qs"], atol=1e-4)
    for i in model.quota_idx:
        q, qbar = model.qd_out[i], model.qbar[i]
        regime = model._regime(i)
        if regime == "in-quota":
            assert q <= qbar + 1e-3
        elif regime == "binding quota":
            assert q == pytest.approx(qbar, abs=1e-3)
        else:
            assert regime == "out-of-quota"
            assert q >= qbar - 1e-3


# --- PathMCP ---------------------------------------------------------------

@pytest.mark.parametrize("target, expected", [(0.5, 0.5), (-1.0, 0.0), (3.0, 1.0)])
def test_path_mcp_interior_and_bounds(target, expected):
    z, info = PathMCP(lambda z: z - target, [0.0], [1.0]).solve([0.2])
    assert info["status"] == "converged"
    assert z[0] == pytest.approx(expected, abs=1e-4)


def test_path_mcp_nonlinear_system():
    def F(z):
        return np.array([z[0] ** 2 + z[1] - 3, z[0] - z[1] + 1])

    z, info = PathMCP(F, [-np.inf] * 2, [np.inf] * 2).solve([2.0, 2.0])
    assert info["status"] == "converged"
    np.testing.assert_allclose(z, [1.0, 2.0], atol=1e-4)


# --- Input validation ------------------------------------------------------

def test_wrong_vector_length_raises():
    with pytest.raises(ValueError, match="'v0' must have 4 entries"):
        ArmingtonTRQ(regions=("a", "b", "c", "d"))


def test_t_out_below_t_in_raises():
    with pytest.raises(ValueError, match="t_out"):
        ArmingtonTRQ(t_in=(0, 0.5, 0), t_out=(0, 0.1, 0))


@pytest.mark.parametrize("method", ["welfare", "summary", "report", "plot_welfare"])
def test_results_require_solve(method):
    with pytest.raises(RuntimeError, match="solve"):
        getattr(ArmingtonTRQ(), method)()


# --- Equilibrium -----------------------------------------------------------

@pytest.mark.parametrize("k", SCENARIOS)
def test_matches_published_tables(k):
    results = run_scenario(k).summary()
    for key in LABELS:
        assert round(results[key], 1) == pytest.approx(PAPER[k][key]), key


@pytest.mark.parametrize("qbar, t_in, t_out, regime", [
    (60, 0.0, 0.5, "in-quota"),
    (15, 0.1, 0.5, "binding quota"),
    (15, 0.0, 0.1, "out-of-quota"),
])
def test_quota_regimes(qbar, t_in, t_out, regime):
    model = ArmingtonTRQ(
        qbar=(0, qbar, 0), t_in=(0, t_in, 0), t_out=(0, t_out, 0)).solve()
    assert_equilibrium(model)
    assert model._regime(1) == regime


def test_several_quotas_and_more_than_three_regions():
    model = ArmingtonTRQ(**SIX_REGIONS).solve()
    assert_equilibrium(model)
    assert [model._regime(i) for i in range(6)] == [
        "no quota", "binding quota", "out-of-quota",
        "binding quota", "binding quota", "no quota"]
    assert list(model.summary()["quota_regions"]) == ["a", "b", "c", "d"]


def test_splitting_a_region_does_not_change_results():
    whole = ArmingtonTRQ().solve()
    split = ArmingtonTRQ(
        regions=("dom", "s1", "s2", "nsub"), v0=(60, 15, 15, 10),
        eps=(1, 10, 10, 10), t0=(0, 0, 0, 0), qbar=(0, 7.5, 7.5, 0),
        t_in=(0, 0.1, 0.1, 0), t_out=(0, 0.5, 0.5, 0)).solve()
    np.testing.assert_allclose(split.p_eq, whole.p_eq[[0, 1, 1, 2]], atol=1e-4)
    assert split.welfare()["total"] == pytest.approx(
        whole.welfare()["total"], abs=1e-3)


# --- Welfare ---------------------------------------------------------------

@pytest.mark.parametrize("t0", [(0, 0, 0), (0, 0.2, 0), (0.05, 0.2, 0.1)])
def test_unchanged_policy_has_no_effect(t0):
    model = ArmingtonTRQ(t0=t0, qbar=NO_QUOTA, t_in=t0, t_out=t0).solve()
    np.testing.assert_allclose(model.p_eq, 1.0)
    w = model.welfare()
    for key in ("dCS", "dPS", "dRev", "quota_rent", "total"):
        assert w[key] == pytest.approx(0, abs=1e-8), key
    assert w["tar_rev0"] == pytest.approx(
        sum(t / (1 + t) * v for t, v in zip(t0, model.v0)))


@pytest.mark.parametrize("eta", [0.5, 1.0, 2.0])
def test_surplus_equals_area_under_curves(eta):
    model = ArmingtonTRQ(eta=eta, t0=(0.05, 0.2, 0.1), t_in=(0, 0.1, 0.1)).solve()
    w = model.welfare()
    dCS = -100 * quad(lambda P: P ** -eta, 1, model.vars_out["P"])[0]
    ps0 = 1 / 1.05  # base producer price; the new domestic tariff is 0
    dPS = quad(lambda p: 60 * (p / ps0) ** model.eps[0], ps0, model.p_eq[0])[0]
    assert w["dCS"] == pytest.approx(dCS)
    assert w["dPS"] == pytest.approx(dPS)


def test_tariff_without_quota_raises_revenue():
    model = ArmingtonTRQ(qbar=NO_QUOTA, t_in=(0, 0.1, 0)).solve()
    w = model.welfare()
    assert w["quota_rent"] == 0
    assert w["tar_rev"] == pytest.approx(0.1 * model.p_eq[1] / 1.1 * model.qd_out[1])


def test_out_of_quota_trq_splits_the_equivalent_tariff_revenue():
    trq = ArmingtonTRQ(t_in=(0, 0, 0), t_out=(0, 0.1, 0)).solve()
    w = trq.welfare()
    w_tariff = ArmingtonTRQ(qbar=NO_QUOTA, t_in=(0, 0.1, 0)).solve().welfare()
    assert w["quota_rent"] == pytest.approx(0.1 * trq.p_eq[1] / 1.1 * 15, abs=1e-4)
    assert w["tar_rev"] + w["quota_rent"] == pytest.approx(w_tariff["tar_rev"], abs=1e-4)
    assert w["total"] == pytest.approx(w_tariff["total"], abs=1e-4)


# --- Output ----------------------------------------------------------------

def test_report_lists_every_region(capsys):
    ArmingtonTRQ(**SIX_REGIONS).solve().report()
    out = capsys.readouterr().out
    rows = [line.split()[0] for line in out.splitlines() if line.strip()]
    assert set(SIX_REGIONS["regions"]) <= set(rows)
    assert "Total welfare" in out


def test_plot_welfare_saves_file(tmp_path):
    path = tmp_path / "welfare.png"
    ArmingtonTRQ().solve().plot_welfare(save=path)
    assert path.stat().st_size > 0
