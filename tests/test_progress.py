"""Progress of a running solve: the CalculiX increments from the .sta (`run.sta_progress`) and the last stage line of the
compute worker log (`Session.progress`, shown by feab_status during a background solve)."""
from feab.app import Session
from feab.backends.calculix.run import sta_progress

STA = """ SUMMARY OF JOB INFORMATION
  STEP      INC     ATT  ITRS     TOT TIME     STEP TIME         INC TIME
     1        1       1     3  0.100000E+00  0.100000E+00  0.100000E+00
     1        2       1     4  0.250000E+00  0.250000E+00  0.150000E+00
     2        1       2     6  0.137000E+01  0.370000E+00  0.370000E+00
"""


def test_sta_progress_reads_the_last_converged_increment(tmp_path):
    p = tmp_path / "job.sta"
    assert sta_progress(p) == ""                                  # not there yet
    p.write_text(STA.split("     1        1")[0], encoding="latin-1")
    assert sta_progress(p) == ""                                  # only the header
    p.write_text(STA, encoding="latin-1")
    assert sta_progress(p) == "step 2 increment 1, total time 1.37"


def test_session_progress_is_the_last_stage_line(tmp_path):
    s = Session(workdir=tmp_path, in_process=True)
    assert s.progress() == ""
    (tmp_path / "worker.log").write_text("stage: load the model (nonlinear_static)\nsome ccx text\n"
                                         "stage: CalculiX step 2 increment 1, total time 1.37 (40 s)\n", encoding="utf-8")
    assert s.progress() == "CalculiX step 2 increment 1, total time 1.37 (40 s)"
    assert "job" not in s.run("status")
    s.job_info = lambda: {"id": "solve-1", "state": "running"}
    assert s.run("status")["job"]["id"] == "solve-1"


def test_stop_diagnosis_reads_a_falling_stiffness_as_a_limit_point():
    """A displacement-controlled reference point whose reaction stops growing: the tangent stiffness dRF/du of the last
    increments falls to zero and below, the diagnosis names it; the last converged increment comes from the .sta."""
    from feab.backends.calculix.nonlinear import reference_stiffness, stop_diagnosis
    u = [0.0, 0.5, 1.0, 1.5, 1.8, 2.0, 2.1]
    rf = [0.0, 5.0, 9.0, 11.0, 11.5, 11.5, 11.2]                      # k = 10, 8, 4, 1.67, 0, -3 N/mm
    hist = {"Head @ (0, 0, 0)": [{"time": t, "U": [0.0, 0.0, z], "RF": [0.0, 0.0, f], "UR": [0, 0, 0]}
                                 for t, z, f in zip(range(len(u)), u, rf)]}
    k = reference_stiffness(hist)["Head @ (0, 0, 0)"]["uz"]
    assert k[-1] < 0 and k[-2] == 0.0 and len(k) == 3
    d = stop_diagnosis("*ERROR: increment size smaller than minimum", STA, hist)
    assert d["last_converged"] == {"step": 2, "increment": 1, "total_time": 1.37}
    assert "limit point" in d["reading"] and "Head @ (0, 0, 0) uz" in d["reading"]
    assert d["reference_points"]["Head @ (0, 0, 0)"]["U"][2] == 2.1
    rising = {"P": [{"time": t, "U": [0, 0, t], "RF": [0, 0, 10.0 * t]} for t in range(4)]}
    assert "a contact that does not settle" in stop_diagnosis("x", "", rising)["reading"]
