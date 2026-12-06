from ci_annotation import delta, fingerprint


def test_approved_difference_requires_the_same_records():
    upstream = {"final.gff": ["removed", "shared"]}
    approved = fingerprint(delta(upstream, {"final.gff": ["added", "shared"]}))
    reordered = fingerprint(delta(upstream, {"final.gff": ["shared", "added"]}))
    changed = fingerprint(delta(upstream, {"final.gff": ["other", "shared"]}))

    assert approved == reordered
    assert approved != changed
