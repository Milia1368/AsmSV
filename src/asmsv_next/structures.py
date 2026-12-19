"""Variant records, VCF coordinate conversion and optional BED exclusion."""
import gzip
import bisect
import logging
from typing import List, Dict, Tuple, Set, Optional, Union
from collections import defaultdict
from asmsv_next.config import SVConfig
logger = logging.getLogger(__name__)

def apply_indel_size_policy(calls):
    """Apply an optional reporting cap without inferring another SV type."""
    limit=SVConfig.MAX_INDEL_SIZE
    if limit==-1:
        return
    for candidate in calls:
        if candidate.type in ('INS','DEL') and candidate.sv_len>limit:
            filters=set(candidate.filter.split(';'))-{'PASS','.'}
            candidate.filter=';'.join(sorted(filters|{'OVERSIZE'}))


class SVCandidate:
    """
    Data structure representing an identified Structural Variant Candidate.
    """
    __slots__ = ('raw_type', 'type', 'chrom', 'pos', 'sv_len', 'read_names', 'info', 'filter', 'sources', 'genotype', 'end', 'q_start', 'q_end', 'mateid', 'id','reference_gap','format_data','source_payload','net_indel')

    def __init__(self, sv_type: str, chrom: str, pos: int, sv_len: int, read_name: Union[str, Set[str], List[str]], info: Dict=None, end: int=None, filter_str: str=None):
        _base = {}
        if info:
            _base.update(info)
        self.info = _base
        self.raw_type = sv_type
        self.type = self._normalize_type(sv_type)
        if self.raw_type != self.type and 'SUBTYPE' not in self.info:
            self.info['SUBTYPE'] = self.raw_type
        self.chrom = chrom
        self.pos = int(pos)
        self.sv_len = abs(int(sv_len))
        self.read_names = set()
        if read_name:
            if isinstance(read_name, str):
                self.read_names.add(read_name)
            else:
                self.read_names.update(read_name)
        self.filter = filter_str if filter_str else 'PASS'
        self.sources: Set[str] = set()
        self.genotype = './.'
        self.format_data = {}
        self.q_start: int = 0
        self.q_end: int = 0
        self.reference_gap = None
        self.source_payload = None
        self.net_indel = None  # Original gap-kernel cut, signed length and forward ALT payload.
        self.mateid: str = ''
        self.id: str = ''
        if end is not None:
            self.end = int(end)
        elif 'END' in self.info:
            self.end = int(self.info['END'])
        elif self.type in ('BND', 'TRA'):
            self.end = self.pos
        elif self.type == 'INS':
            self.end = self.pos + int(self.info.get('REPLACED_REF_LEN', 0))
        else:
            self.end = self.pos + self.sv_len

    @staticmethod
    def _normalize_type(raw_type: str) -> str:
        rt = raw_type.upper()
        if rt == 'REGION':
            return 'REGION'
        if rt == 'DELINS':
            return 'DELINS'
        if rt == 'CPX':
            return 'CPX'
        if 'CSV' in rt:
            return 'CSV'
        if 'DUP' in rt:
            return 'DUP'
        if 'Inv' in rt:
            return 'INV'
        if 'INV' in rt:
            return 'INV'
        if 'TRA' in rt:
            return 'TRA'
        if 'INS' in rt:
            return 'INS'
        if 'DEL' in rt:
            return 'DEL'
        return 'BND'

    def record_id(self, index):
        return self.id or f'SV.{self.type}.{index:06d}'

    def to_vcf_record(self, sv_id_index: int, alt_allele: bool=True, reference=None) -> Tuple:
        """Transforms candidate data into a VCF-compliant tuple record."""
        sv_id = self.record_id(sv_id_index)
        position=self.pos
        end=self.end
        right_padded=False
        anchor_base = self._safe_fetch_ref(reference, self.chrom, max(0, self.pos - 1), self.pos) if reference else 'N'
        if position==0 and reference is not None and alt_allele and self.type in ('INS','DEL','DELINS'):
            # A sequence allele starting at the first reference base has no
            # preceding base. Preserve the exact allele with a real right flank.
            flank=reference.fetch(self.chrom,end,end+1).upper()
            if flank and (self.type=='DEL' or self.info.get('SEQ')):
                position,end,anchor_base,right_padded=1,end+1,flank,True
        ref_val = anchor_base
        alt_val = f'<{self.type}>'
        info_list = [f'SVTYPE={self.type}', f'END={end}']
        if right_padded:
            info_list.append('RIGHT_PADDED')
        if self.type not in ('BND', 'TRA', 'REGION'):
            val = int(self.info['NET_LEN']) if self.type in ('DELINS','CSV','CPX') and 'NET_LEN' in self.info else -self.sv_len if self.type == 'DEL' else self.sv_len
            info_list.append(f'SVLEN={val}')
        if self.type == 'BND':
            alt_val = self._format_bnd_alt(anchor_base)
        if self.type in ('BND', 'TRA'):
            if 'CHR2' in self.info:
                info_list.append(f"CHR2={self.info['CHR2']}")
            if 'POS2' in self.info:
                info_list.append(f"POS2={self.info['POS2']}")
        elif alt_allele:
            use_full_seq = SVConfig.ENABLE_LARGE_SEQUENCE or self.sv_len < SVConfig.MAX_ALLELE_LEN
            if self.type == 'DELINS' or self.info.get('ALLELE_MODEL') == 'REPLACEMENT':
                inserted = self.info.get('SEQ', '')
                deleted = self._safe_fetch_ref(reference,self.chrom,self.pos,self.end) if reference else ''
                if inserted and reference and len(deleted) == self.end-self.pos:
                    ref_val,alt_val = (deleted+anchor_base,inserted+anchor_base) if right_padded else (anchor_base+deleted,anchor_base+inserted)
            elif self.type == 'INS':
                ins_seq = self.info.get('SEQ', '')
                # A display threshold must not discard an observed insertion.
                alt_val = (ins_seq+anchor_base if right_padded else anchor_base+ins_seq) if ins_seq else '<INS>'
            elif self.type == 'DEL':
                if reference and (use_full_seq or right_padded or self.info.get('INDEL_PROJECTION') == 'NET_LENGTH'):
                    deleted_seq = self._safe_fetch_ref(reference, self.chrom, self.pos, self.end)
                    if len(deleted_seq) == self.sv_len:
                        ref_val = deleted_seq + anchor_base if right_padded else anchor_base + deleted_seq
                        alt_val = anchor_base
                    else:
                        alt_val = '<DEL>'
                else:
                    alt_val = '<DEL>'
            elif self.type in ('DUP', 'INV', 'TRA', 'CSV','CPX'):
                alt_val = '<DUP:TANDEM>' if self.type=='DUP' and self.info.get('DUP_MODE')=='TANDEM' else f'<{self.raw_type}>'
        if self.read_names:
            self.info['RNAMES'] = ','.join(sorted(self.read_names))
        exclude = {'SEQ', 'CHR2', 'POS2', 'END', 'SVLEN', 'SVTYPE', 'MATEID','STRUCTURE_KEY','SOURCE_SIGNATURE','IMPRECISE'}
        if self.info.get('IMPRECISE'):
            info_list.append('IMPRECISE')
        if self.mateid:
            info_list.append(f'MATEID={self.mateid}')
        for (k, v) in self.info.items():
            if k not in exclude and v is not None and (v != ''):
                if isinstance(v, float):
                    info_list.append(f'{k}={v:.3f}')
                else:
                    info_list.append(f'{k}={v}')
        fields = ['GT'] + [key for key in ('PS', 'FT') if key in self.format_data]
        values = [self.genotype] + [str(self.format_data[key]) for key in fields[1:]]
        return (self.chrom, str(position), sv_id, ref_val, alt_val, '.', self.filter, ';'.join(info_list), ':'.join(fields), ':'.join(values))

    def _format_bnd_alt(self, ref_base: str) -> str:
        """Generates VCF 4.2 compliant BND ALT strings."""
        if self.info.get('ROLE') == 'SINGLE_BREAKEND':
            return ref_base + '.' if self.info['BREAKEND_SIDE'] == 'R' else '.' + ref_base
        chr2 = self.info.get('CHR2')
        pos2 = self.info.get('POS2')
        if not chr2 or pos2 is None:
            return '<TRA>'
        strands = self.info.get('STRANDS', '+-')
        inserted = self.info.get('BND_INSERTION', '')
        p = f'{chr2}:{pos2}'
        if strands == '++':
            return f'{ref_base}{inserted}[{p}['
        elif strands == '--':
            return f']{p}]{inserted}{ref_base}'
        elif strands == '+-':
            return f'{ref_base}{inserted}]{p}]'
        elif strands == '-+':
            return f'[{p}[{inserted}{ref_base}'
        return '<TRA>'

    def _safe_fetch_ref(self, fasta, chrom: str, start: int, end: int) -> str:
        """Safely fetches reference sequences handling absent contigs seamlessly."""
        if not fasta:
            return 'N'
        try:
            seq = fasta.fetch(chrom, start, end).upper()
            return seq or 'N'
        except (ValueError, KeyError):
            alt_chrom = chrom.replace('chr', '') if 'chr' in chrom else f'chr{chrom}'
            try:
                seq = fasta.fetch(alt_chrom, start, end).upper()
                return seq or 'N'
            except (KeyError, ValueError):
                return 'N'

class BedMaskFilter:
    """BED file based region masking filter."""
    __slots__ = ('regions', 'region_starts', 'bed_path', 'is_active')

    def __init__(self, bed_path: Optional[str]):
        self.regions: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
        self.region_starts: Dict[str, List[int]] = {}
        self.bed_path = bed_path
        self.is_active = False
        if bed_path:
            self._load_bed()
            self.is_active = True
            logger.info(f'Loaded mask regions from: {bed_path}')

    def _load_bed(self):
        intervals = defaultdict(list)
        opener = gzip.open if str(self.bed_path).endswith(('.gz', '.bgz')) else open
        with opener(self.bed_path, 'rt') as stream:
            for number, line in enumerate(stream, 1):
                line = line.strip()
                if not line or line.startswith(('#', 'track ', 'browser ')):
                    continue
                fields = line.split()
                try:
                    start, end = int(fields[1]), int(fields[2])
                    if not 0 <= start <= end:
                        raise ValueError
                except (IndexError, ValueError) as exc:
                    raise ValueError(f'{self.bed_path}:{number}: expected chromosome and nonnegative BED start <= end') from exc
                if end > start:
                    intervals[fields[0]].append((start, end))
        for chrom, coords in intervals.items():
            merged = []
            for start, end in sorted(coords):
                if merged and start <= merged[-1][1]:
                    merged[-1] = (merged[-1][0], max(merged[-1][1], end))
                else:
                    merged.append((start, end))
            self.regions[chrom] = merged
            self.region_starts[chrom] = [r[0] for r in merged]

    def is_overlapped(self, chrom: str, start: int, end: int, threshold_ratio: float=0.5) -> bool:
        """Determines if a given interval significantly overlaps with masked regions."""
        if not self.is_active or chrom not in self.regions:
            return False
        sv_len = end - start
        (query_start, query_end) = (start, start + 1) if sv_len <= 0 else (start, end)
        query_len = max(1, sv_len)
        starts_idx = self.region_starts[chrom]
        idx = bisect.bisect_right(starts_idx, query_end)
        total_overlap = 0
        for i in range(idx - 1, -1, -1):
            (r_start, r_end) = self.regions[chrom][i]
            if r_end <= query_start:
                break
            (ov_s, ov_e) = (max(query_start, r_start), min(query_end, r_end))
            if ov_e > ov_s:
                total_overlap += ov_e - ov_s
        return total_overlap / query_len >= threshold_ratio

def filter_candidates_by_mask(candidates: List[SVCandidate], mask_filter: BedMaskFilter) -> List[SVCandidate]:
    """Filters a list of SVs dropping those falling into masked BED regions."""
    if not mask_filter.is_active:
        return candidates
    filtered_svs = []
    masked_parents = set()
    mask_ratio_threshold = 0.5
    for sv in candidates:
        is_masked = mask_filter.is_overlapped(sv.chrom, sv.pos, sv.end, mask_ratio_threshold)
        if not is_masked and sv.type == 'BND':
            chr2 = sv.info.get('CHR2')
            pos2 = sv.info.get('POS2')
            if chr2 and pos2:
                try:
                    p2 = int(pos2)
                    if mask_filter.is_overlapped(chr2, p2 - 10, p2 + 10, 0.01):
                        is_masked = True
                except (ValueError, TypeError):
                    pass
        if not is_masked:
            filtered_svs.append(sv)
        elif sv.info.get('ROLE') == 'EVENT' and sv.id:
            masked_parents.add(sv.id)
    if masked_parents:
        kept = []
        for sv in filtered_svs:
            parents = sv.info.get('PARENT_EVENT')
            if parents:
                visible = [p for p in parents.split(',') if p not in masked_parents]
                if not visible:
                    continue
                sv.info['PARENT_EVENT'] = ','.join(visible)
            kept.append(sv)
        filtered_svs = kept
    removed_count = len(candidates) - len(filtered_svs)
    if removed_count > 0:
        logger.info(f'BedMaskFilter: Removed {removed_count} masked variants.')
    return filtered_svs
