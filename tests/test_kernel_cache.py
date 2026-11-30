"""The matrix cache of the compute worker (`feab.kernel.cache`): reuse by content, one entry per kind, read-only values,
eviction by a kind's new key or by the memory limit (not by being unused in a job), off outside the worker."""
import numpy as np
import pytest

from feab.kernel import cache


@pytest.fixture
def on():
    cache.enabled = True
    yield
    cache.enabled = False
    cache._store.clear()
    cache._frozen.clear()
    cache.end_job()


def test_reuse_by_content_and_read_only_values(on):
    made = []

    def make():
        made.append(1)
        return np.arange(5.0), (np.ones(3), 7)

    x = np.linspace(0, 1, 7)
    a = cache.memo("K", (x, 3), make)
    assert cache.memo("K", (x.copy(), 3), make) is a and len(made) == 1 and cache.hits == ["K"]
    assert not a[0].flags.writeable and not a[1][0].flags.writeable            # arrays in tuples are frozen
    with pytest.raises(ValueError):
        a[0][0] = 9.0                                      # a caller that wants to change a shared value has to copy it
    assert cache.memo("K", (x, 3), make) is a and len(made) == 1
    cache.memo("K", (x, 4), make)                          # other inputs: the old entry is replaced
    assert len(made) == 2 and len(cache._store) == 1


def test_a_stored_array_as_input_of_the_next_kind_is_hashed_once_and_equals_a_copy(on):
    big = cache.memo("K", (np.zeros(2),), lambda: np.arange(100000.0) ** 1.5)
    k1 = cache._digest(big)
    assert cache._frozen[id(big)][1] is not None                               # remembered (it cannot change)
    assert cache._digest(big.copy()) == k1                                     # the same content, a writeable copy: the same key
    m = cache.memo("M", (big,), lambda: np.ones(2))
    assert cache.memo("M", (big.copy(),), lambda: np.zeros(2)) is m            # a hit by content, whichever way the input comes
    big.flags.writeable = True                                                 # written again by someone: hashed by its bytes
    big[0] = -1.0
    assert cache._digest(big) != k1


def test_unused_kinds_survive_a_job_and_go_by_the_memory_limit_least_recently_used_first(on, monkeypatch):
    x = np.arange(4.0)
    for kind in "KMA":
        cache.memo(kind, (x,), lambda: np.zeros(1000))                         # 8000 bytes each
    cache.end_job()
    cache.memo("rainflow", (x,), lambda: np.zeros(10))                         # a job that uses none of K, M, A
    cache.end_job()
    assert set(cache._store) == {"K", "M", "A", "rainflow"}
    cache.memo("M", (x,), lambda: np.zeros(1000))                              # a hit: M is now the most recently used
    monkeypatch.setattr(cache, "limit_bytes", lambda: 17000)
    cache.end_job()                                                            # over the limit: the unused, oldest first
    assert list(cache._store) == ["A", "rainflow", "M"] and cache.size() <= 17000        # only K (the oldest) had to go
    monkeypatch.setattr(cache, "limit_bytes", lambda: 9000)
    cache.end_job()                                                            # no kind used in this job: the oldest first again
    assert list(cache._store) == ["rainflow", "M"] and cache.size() <= 9000
    cache.release(keep=("rainflow",))
    assert set(cache._store) == {"rainflow"}


def test_the_limit_is_a_fraction_of_the_free_memory_and_the_cache_itself(on):
    psutil = pytest.importorskip("psutil")
    cache.memo("K", (np.zeros(1),), lambda: np.zeros(125000))                  # 1 MB
    assert cache.limit_bytes() == pytest.approx(cache.MAX_FRACTION * (psutil.virtual_memory().available + 1_000_000), rel=0.01)


def test_a_plan_that_does_not_fit_gives_the_cached_matrices_back(on, monkeypatch):
    from feab.kernel import solver
    cache.memo("M3", (np.zeros(1),), lambda: np.zeros(1000))
    cache.memo("analysis", (np.zeros(1),), lambda: np.zeros(1000))
    monkeypatch.setattr(solver, "default_budget_gb", lambda: 0.001 if cache.size() > 9000 else 5.0)
    assert solver._budget_after_release(0.001, True, 0.5) == 5.0 and set(cache._store) == {"analysis"}
    cache.memo("M3", (np.zeros(1),), lambda: np.zeros(1000))
    assert solver._budget_after_release(0.001, False, 0.5) == 0.001 and "M3" in cache._store     # an explicit budget stays
    assert solver._budget_after_release(1.0, True, 0.5) == 1.0 and "M3" in cache._store           # it fits: nothing is given back


def test_off_outside_the_worker():
    assert not cache.enabled
    v = cache.memo("K", (np.zeros(2),), lambda: [1])
    assert cache.memo("K", (np.zeros(2),), lambda: [1]) is not v and not cache._store
