"""Banded & k-mer anchored affine-gap DNA sequence aligner."""

from __future__ import annotations

from bisect import bisect_left

from biotool.models import AlignmentResult

_MATCH_SCORE = 2
_MISMATCH_SCORE = -4
_GAP_OPEN = -5
_GAP_EXTEND = -1
_NEG_INF = -(10**9)

# State codes for traceback: 0=M, 1=Ix (deletion in query), 2=Iy (insertion in query)
_STATE_M = 0
_STATE_IX = 1
_STATE_IY = 2


def align_sequences(ref: str, query: str) -> AlignmentResult:
    """Globally align a query DNA sequence to a reference sequence."""
    ref_u = ref.upper()
    query_u = query.upper()

    if not ref_u and not query_u:
        return AlignmentResult("", "", "", 100.0, 0, 0, 0, 0, 0)
    if not ref_u:
        cigar = f"{len(query_u)}I"
        return AlignmentResult(
            "-" * len(query_u),
            query_u,
            cigar,
            0.0,
            0,
            0,
            len(query_u),
            0,
            _GAP_OPEN + len(query_u) * _GAP_EXTEND,
        )
    if not query_u:
        cigar = f"{len(ref_u)}D"
        return AlignmentResult(
            ref_u,
            "-" * len(ref_u),
            cigar,
            0.0,
            0,
            0,
            0,
            len(ref_u),
            _GAP_OPEN + len(ref_u) * _GAP_EXTEND,
        )
    if ref_u == query_u:
        return AlignmentResult(
            ref_u,
            query_u,
            f"{len(ref_u)}=",
            100.0,
            len(ref_u),
            0,
            0,
            0,
            len(ref_u) * _MATCH_SCORE,
        )

    aligned_r, aligned_q, score = _anchored_align(ref_u, query_u)
    return _build_result(aligned_r, aligned_q, score)


def _build_result(aligned_r: str, aligned_q: str, score: int) -> AlignmentResult:
    matches = 0
    mismatches = 0
    insertions = 0
    deletions = 0
    ops: list[str] = []

    for r_ch, q_ch in zip(aligned_r, aligned_q, strict=True):
        if r_ch == "-":
            insertions += 1
            ops.append("I")
        elif q_ch == "-":
            deletions += 1
            ops.append("D")
        elif r_ch == q_ch:
            matches += 1
            ops.append("=")
        else:
            mismatches += 1
            ops.append("X")

    cigar_parts: list[str] = []
    if ops:
        cur = ops[0]
        count = 1
        for op in ops[1:]:
            if op == cur:
                count += 1
            else:
                cigar_parts.append(f"{count}{cur}")
                cur = op
                count = 1
        cigar_parts.append(f"{count}{cur}")

    total_cols = len(aligned_r)
    identity = round((matches / total_cols) * 100.0, 2) if total_cols else 100.0
    return AlignmentResult(
        aligned_ref=aligned_r,
        aligned_query=aligned_q,
        cigar="".join(cigar_parts),
        identity_percent=identity,
        matches=matches,
        mismatches=mismatches,
        insertions=insertions,
        deletions=deletions,
        score=score,
    )


def _anchored_align(ref: str, query: str) -> tuple[str, str, int]:
    """Strip exact collars, chain unique k-mers when helpful, then run Gotoh DP."""
    collar = 16
    min_len = min(len(ref), len(query))

    prefix_len = 0
    while prefix_len < min_len and ref[prefix_len] == query[prefix_len]:
        prefix_len += 1
    prefix_keep = max(0, prefix_len - collar)

    suffix_len = 0
    rem_r = len(ref) - prefix_keep
    rem_q = len(query) - prefix_keep
    max_suf = min(rem_r, rem_q)
    while (
        suffix_len < max_suf
        and ref[len(ref) - 1 - suffix_len] == query[len(query) - 1 - suffix_len]
    ):
        suffix_len += 1
    suffix_keep = max(0, suffix_len - collar)

    mid_r_end = len(ref) - suffix_keep
    mid_q_end = len(query) - suffix_keep
    mid_r = ref[prefix_keep:mid_r_end]
    mid_q = query[prefix_keep:mid_q_end]

    anchors = _find_unique_anchors(mid_r, mid_q, k=17) if max(len(mid_r), len(mid_q)) > 600 else []

    aligned_parts_r: list[str] = []
    aligned_parts_q: list[str] = []
    total_score = 0

    if prefix_keep > 0:
        seg = ref[:prefix_keep]
        aligned_parts_r.append(seg)
        aligned_parts_q.append(seg)
        total_score += prefix_keep * _MATCH_SCORE

    if anchors:
        r_cursor = 0
        q_cursor = 0
        for r_pos, q_pos, k_len in anchors:
            if r_pos < r_cursor or q_pos < q_cursor:
                continue
            sub_r = mid_r[r_cursor:r_pos]
            sub_q = mid_q[q_cursor:q_pos]
            ar, aq, sc = _dp_align_dispatch(sub_r, sub_q)
            aligned_parts_r.append(ar)
            aligned_parts_q.append(aq)
            total_score += sc

            anchor_seq = mid_r[r_pos : r_pos + k_len]
            aligned_parts_r.append(anchor_seq)
            aligned_parts_q.append(anchor_seq)
            total_score += k_len * _MATCH_SCORE
            r_cursor = r_pos + k_len
            q_cursor = q_pos + k_len

        tail_r = mid_r[r_cursor:]
        tail_q = mid_q[q_cursor:]
        ar, aq, sc = _dp_align_dispatch(tail_r, tail_q)
        aligned_parts_r.append(ar)
        aligned_parts_q.append(aq)
        total_score += sc
    else:
        ar, aq, sc = _dp_align_dispatch(mid_r, mid_q)
        aligned_parts_r.append(ar)
        aligned_parts_q.append(aq)
        total_score += sc

    if suffix_keep > 0:
        seg = ref[mid_r_end:]
        aligned_parts_r.append(seg)
        aligned_parts_q.append(seg)
        total_score += suffix_keep * _MATCH_SCORE

    return "".join(aligned_parts_r), "".join(aligned_parts_q), total_score


def _find_unique_anchors(ref: str, query: str, k: int = 17) -> list[tuple[int, int, int]]:
    """Return non-overlapping LIS of unique exact k-mer anchors."""
    if len(ref) < k or len(query) < k:
        return []

    ref_counts: dict[str, int] = {}
    ref_pos_map: dict[str, int] = {}
    for i in range(0, len(ref) - k + 1):
        kmer = ref[i : i + k]
        ref_counts[kmer] = ref_counts.get(kmer, 0) + 1
        ref_pos_map[kmer] = i

    q_counts: dict[str, int] = {}
    q_pos_map: dict[str, int] = {}
    for j in range(0, len(query) - k + 1):
        kmer = query[j : j + k]
        q_counts[kmer] = q_counts.get(kmer, 0) + 1
        q_pos_map[kmer] = j

    candidates = [
        (ref_pos_map[km], q_pos_map[km])
        for km, cnt in ref_counts.items()
        if cnt == 1 and q_counts.get(km, 0) == 1
    ]
    if not candidates:
        return []
    candidates.sort(key=lambda item: item[0])

    # Patience-style LIS on query position
    tails: list[int] = []
    tail_indices: list[int] = []
    prev_idx = [-1] * len(candidates)

    for idx, (_, q_pos) in enumerate(candidates):
        pos = bisect_left(tails, q_pos)
        if pos == len(tails):
            tails.append(q_pos)
            tail_indices.append(idx)
        else:
            tails[pos] = q_pos
            tail_indices[pos] = idx
        if pos > 0:
            prev_idx[idx] = tail_indices[pos - 1]

    chain: list[tuple[int, int]] = []
    cur = tail_indices[-1]
    while cur != -1:
        chain.append(candidates[cur])
        cur = prev_idx[cur]
    chain.reverse()

    merged: list[tuple[int, int, int]] = []
    for r_p, q_p in chain:
        if not merged:
            merged.append((r_p, q_p, k))
            continue
        pr, pq, pk = merged[-1]
        if r_p >= pr + pk and q_p >= pq + pk:
            merged.append((r_p, q_p, k))
        elif r_p - pr == q_p - pq and r_p <= pr + pk:
            new_len = (r_p + k) - pr
            merged[-1] = (pr, pq, new_len)
    return merged


def _dp_align_dispatch(ref: str, query: str) -> tuple[str, str, int]:
    if not ref and not query:
        return "", "", 0
    if not ref:
        return "-" * len(query), query, _GAP_OPEN + len(query) * _GAP_EXTEND
    if not query:
        return ref, "-" * len(ref), _GAP_OPEN + len(ref) * _GAP_EXTEND
    if ref == query:
        return ref, query, len(ref) * _MATCH_SCORE

    max_len = max(len(ref), len(query))
    if max_len <= 450:
        return _gotoh_banded(ref, query, band=max_len + 1)

    band = max(64, abs(len(ref) - len(query)) + 64)
    return _gotoh_banded(ref, query, band=band)


def _gotoh_banded(ref: str, query: str, band: int) -> tuple[str, str, int]:
    """Banded Gotoh affine-gap global alignment."""
    n = len(ref)
    m = len(query)
    if band >= max(n, m):
        band = max(n, m) + 1

    # Store compact state dicts or offset arrays per row for banded DP
    def j_bounds(i: int) -> tuple[int, int]:
        center = (i * m) // n if n else 0
        lo = max(0, center - band)
        hi = min(m, center + band)
        return lo, hi

    m_rows: list[dict[int, int]] = [{} for _ in range(n + 1)]
    ix_rows: list[dict[int, int]] = [{} for _ in range(n + 1)]
    iy_rows: list[dict[int, int]] = [{} for _ in range(n + 1)]
    tb_m: list[dict[int, int]] = [{} for _ in range(n + 1)]
    tb_ix: list[dict[int, int]] = [{} for _ in range(n + 1)]
    tb_iy: list[dict[int, int]] = [{} for _ in range(n + 1)]

    m_rows[0][0] = 0
    ix_rows[0][0] = _NEG_INF
    iy_rows[0][0] = _NEG_INF

    lo0, hi0 = j_bounds(0)
    for j in range(1, hi0 + 1):
        m_rows[0][j] = _NEG_INF
        ix_rows[0][j] = _NEG_INF
        iy_rows[0][j] = _GAP_OPEN + j * _GAP_EXTEND
        tb_iy[0][j] = _STATE_IY

    for i in range(1, n + 1):
        lo, hi = j_bounds(i)
        r_ch = ref[i - 1]
        prev_m = m_rows[i - 1]
        prev_ix = ix_rows[i - 1]
        prev_iy = iy_rows[i - 1]
        cur_m = m_rows[i]
        cur_ix = ix_rows[i]
        cur_iy = iy_rows[i]
        cur_tb_m = tb_m[i]
        cur_tb_ix = tb_ix[i]
        cur_tb_iy = tb_iy[i]

        if lo == 0:
            cur_m[0] = _NEG_INF
            cur_ix[0] = _GAP_OPEN + i * _GAP_EXTEND
            cur_iy[0] = _NEG_INF
            cur_tb_ix[0] = _STATE_IX
            j_start = 1
        else:
            j_start = lo

        for j in range(j_start, hi + 1):
            # M[i, j]
            sub = _MATCH_SCORE if r_ch == query[j - 1] else _MISMATCH_SCORE
            pm = prev_m.get(j - 1, _NEG_INF)
            pix = prev_ix.get(j - 1, _NEG_INF)
            piy = prev_iy.get(j - 1, _NEG_INF)
            best_m = pm
            src_m = _STATE_M
            if pix > best_m:
                best_m = pix
                src_m = _STATE_IX
            if piy > best_m:
                best_m = piy
                src_m = _STATE_IY
            cur_m[j] = best_m + sub if best_m > _NEG_INF // 2 else _NEG_INF
            cur_tb_m[j] = src_m

            # Ix[i, j]: ref[i-1] aligned to '-'
            open_ix = prev_m.get(j, _NEG_INF) + _GAP_OPEN + _GAP_EXTEND
            ext_ix = prev_ix.get(j, _NEG_INF) + _GAP_EXTEND
            open_iy_to_ix = prev_iy.get(j, _NEG_INF) + _GAP_OPEN + _GAP_EXTEND
            if ext_ix >= open_ix and ext_ix >= open_iy_to_ix:
                cur_ix[j] = ext_ix
                cur_tb_ix[j] = _STATE_IX
            elif open_ix >= open_iy_to_ix:
                cur_ix[j] = open_ix
                cur_tb_ix[j] = _STATE_M
            else:
                cur_ix[j] = open_iy_to_ix
                cur_tb_ix[j] = _STATE_IY

            # Iy[i, j]: '-' aligned to query[j-1]
            open_iy = cur_m.get(j - 1, _NEG_INF) + _GAP_OPEN + _GAP_EXTEND
            ext_iy = cur_iy.get(j - 1, _NEG_INF) + _GAP_EXTEND
            open_ix_to_iy = cur_ix.get(j - 1, _NEG_INF) + _GAP_OPEN + _GAP_EXTEND
            if ext_iy >= open_iy and ext_iy >= open_ix_to_iy:
                cur_iy[j] = ext_iy
                cur_tb_iy[j] = _STATE_IY
            elif open_iy >= open_ix_to_iy:
                cur_iy[j] = open_iy
                cur_tb_iy[j] = _STATE_M
            else:
                cur_iy[j] = open_ix_to_iy
                cur_tb_iy[j] = _STATE_IX

    end_m = m_rows[n].get(m, _NEG_INF)
    end_ix = ix_rows[n].get(m, _NEG_INF)
    end_iy = iy_rows[n].get(m, _NEG_INF)

    if end_m >= end_ix and end_m >= end_iy:
        state = _STATE_M
        best_score = end_m
    elif end_ix >= end_iy:
        state = _STATE_IX
        best_score = end_ix
    else:
        state = _STATE_IY
        best_score = end_iy

    aligned_r: list[str] = []
    aligned_q: list[str] = []
    i, j = n, m
    while i > 0 or j > 0:
        if state == _STATE_M:
            state = tb_m[i][j]
            aligned_r.append(ref[i - 1])
            aligned_q.append(query[j - 1])
            i -= 1
            j -= 1
        elif state == _STATE_IX:
            state = tb_ix[i][j]
            aligned_r.append(ref[i - 1])
            aligned_q.append("-")
            i -= 1
        else:
            state = tb_iy[i][j]
            aligned_r.append("-")
            aligned_q.append(query[j - 1])
            j -= 1

    aligned_r.reverse()
    aligned_q.reverse()
    return "".join(aligned_r), "".join(aligned_q), best_score
