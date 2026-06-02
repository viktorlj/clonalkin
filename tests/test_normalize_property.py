"""Property test: the canonical key is invariant to allele representation (§3.5).

The same variant re-expressed with extra shared flanking bases (and the position
shifted to compensate) must collapse to the same canonical key — this is what lets
a variant called in two representations match.

**Scope.** Pure parsimony trimming is provably representation-invariant for
substitutions/MNVs and for indels whose boundary bases are not part of a flanking
repeat. Fully resolving an indel inside a tandem repeat/homopolymer (e.g. *where*
in a run of A's an inserted A "really" sits) requires left-alignment against the
reference FASTA, which clonalkin does not load; it instead relies on uniform
calling of both samples. This caveat is recorded in ``findings.md``. We therefore
constrain the generated core to have distinct first and last bases (no repeat
boundary), the regime where invariance holds exactly.
"""

from hypothesis import assume, given
from hypothesis import strategies as st

from clonalkin.io.normalize import canonical_key

_core = st.text(alphabet="ACGT", min_size=1, max_size=4)
_flank = st.text(alphabet="ACGT", min_size=0, max_size=3)


@given(
    ref=_core,
    alt=_core,
    prefix=_flank,
    suffix=_flank,
    pos=st.integers(min_value=100, max_value=10_000),
)
def test_shared_flanks_do_not_change_key(
    ref: str, alt: str, prefix: str, suffix: str, pos: int
) -> None:
    # A real variant with a primitive (already-minimal) core: distinct boundaries
    # so no repeat ambiguity is introduced by padding.
    assume(ref != alt)
    assume(ref[0] != alt[0] and ref[-1] != alt[-1])

    bare = canonical_key("1", pos, ref, alt)
    padded = canonical_key(
        "1",
        pos - len(prefix),
        prefix + ref + suffix,
        prefix + alt + suffix,
    )
    assert bare == padded
