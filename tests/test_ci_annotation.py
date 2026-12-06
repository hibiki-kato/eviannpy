import pytest

from ci_annotation import check_baseline, parse_scores


SCORES = {"transcript": 51.6, "cds": 70.5, "gene": 82.9, "coding_gene": 85.7}


def test_evaluator_must_report_each_metric_once():
    output = (
        "Transcript Sensitivity: 51.6 Precision: 51.6 F1: 51.6\n"
        "CDS Sensitivity: 67.4 Precision: 73.9 F1: 70.5\n"
        "Gene Sensitivity: 75.2 Precision: 92.4 F1: 82.9\n"
        "Coding Gene Sensitivity: 82.3 Precision: 89.5 F1: 85.7\n"
    )
    assert parse_scores(output) == SCORES
    with pytest.raises(ValueError, match="four F1 scores"):
        parse_scores(output + output.splitlines()[0])


@pytest.mark.parametrize("measured_cds", [70.6, 70.4])
def test_ratchet_rejects_any_measured_change_and_suggests_measured_json(measured_cds):
    baseline = {"case": SCORES}
    measured = {"case": SCORES | {"cds": measured_cds}}

    errors, replacements = check_baseline(measured, baseline, baseline)

    assert errors == [f"case cds: baseline 70.5, measured {measured_cds:.1f}"]
    assert replacements == measured


def test_ratchet_requires_a_reason_when_the_baseline_drops():
    previous = {"case": SCORES}
    measured = {"case": SCORES | {"cds": 70.4}}
    without_reason = {"case": measured["case"] | {"reason": " \n"}}
    justified = {"case": measured["case"] | {"reason": "Drops unsupported models on the S. pombe fixture"}}

    assert check_baseline(measured, without_reason, previous) == (
        ["case: lowered cds requires a non-empty reason"], {},
    )
    assert check_baseline(measured, justified, previous) == ([], {})
    assert check_baseline(previous, justified, previous)[0]


def test_tolerance_accepts_small_platform_differences_without_proposing_a_baseline():
    baseline = {"case": SCORES}
    close = {"case": SCORES | {"transcript": 51.8, "cds": 70.4}}
    far = {"case": SCORES | {"gene": 83.2}}

    assert check_baseline(close, baseline, baseline, tolerance=0.2) == ([], {})
    assert check_baseline(far, baseline, baseline, tolerance=0.2) == (
        ["case gene: baseline 82.9, measured 83.2"], {},
    )
