"""Exact-sequence grouping for the first PROFILE-R01 consumer.

First-seen IDs remain representatives; distinct record IDs remain aliases.
This is not locus deduplication or the full canonical accession registry.
"""
from .sequence import sequence_sha256


def dedup(records):
    seen, aliases = {}, {}
    for name, seq in records:
        key = sequence_sha256(seq)
        if key not in seen:
            seen[key] = (name, seq)
            aliases[name] = []
        aliases[seen[key][0]].append(name)
    return list(seen.values()), aliases
