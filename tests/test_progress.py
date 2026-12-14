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
