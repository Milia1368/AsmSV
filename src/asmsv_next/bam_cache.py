"""Validate externally sorted BAMs without trusting filenames or headers alone."""
import hashlib
import json
from pathlib import Path

import pysam


def bam_header(path):
    pysam.quickcheck(str(path))
    with pysam.AlignmentFile(str(path), 'rb') as stream:
        return stream.header.to_dict()


def same_dictionary(source, candidate):
    # Record reference IDs and read-group meanings must also remain unchanged.
    return all(source.get(key, []) == candidate.get(key, []) for key in ('SQ', 'RG'))


def has_sort_receipt(candidate, source_proof, candidate_proof):
    candidate=Path(candidate)
    receipts=[Path(str(candidate)+'.json')]
    if candidate.name.endswith('.qname.bam'):
        receipts.append(candidate.with_name(candidate.name[:-len('.qname.bam')]+'.json'))
    for path in receipts:
        try:
            saved=json.loads(path.read_text())
            if (saved.get('schema') in ('asmsv-sort-cache-v1','asmsv-sort-cache-v2') and
                    saved.get('source')==source_proof and saved.get('cache')==candidate_proof):
                return True
        except (OSError,ValueError,AttributeError):
            pass
    return False


def alignment_signature(path, require_grouped=False):
    """Count + two order-independent SHA256 accumulators of exact SAM records.

    This checks all alignments, CIGARs, sequences and tags, not only QNAMEs.
    Sorting may add @PG header lines; record content must stay the same.
    """
    count = total = xor = 0
    modulus = 1 << 256
    seen = set()
    previous = None
    with pysam.AlignmentFile(str(path), 'rb') as stream:
        for row in stream:
            if require_grouped and row.query_name != previous:
                if row.query_name in seen:
                    raise ValueError('BAM query groups are not contiguous: '+str(path))
                seen.add(row.query_name)
                previous = row.query_name
            value = int.from_bytes(hashlib.sha256(row.to_string().encode()).digest(), 'big')
            count += 1
            total = (total+value) % modulus
            xor ^= value
    return dict(records=count, sha256_sum=f'{total:064x}', sha256_xor=f'{xor:064x}')
