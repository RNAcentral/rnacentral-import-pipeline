# -*- coding: utf-8 -*-

"""
Copyright [2009-2018] EMBL-European Bioinformatics Institute
Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at
http://www.apache.org/licenses/LICENSE-2.0
Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.
"""

import collections
import re
import typing as ty

CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")

# minimap2's default -G for spliced alignment
MAX_INTRON = 200000


def cigar(fields: ty.List[str]) -> str:
    for field in fields[12:]:
        if field.startswith("cg:Z:"):
            return field[5:]
    raise ValueError(f"No cg:Z: tag for {fields[0]}; run minimap2 with -c")


def join(a: ty.List[str], b: ty.List[str]) -> ty.Optional[ty.List[str]]:
    if a[4] != b[4] or a[5] != b[5]:
        return None
    q_size = int(a[1])

    def span(f):
        start, end = int(f[2]), int(f[3])
        return (start, end) if f[4] == "+" else (q_size - end, q_size - start)

    (a_start, a_end), (b_start, b_end) = span(a), span(b)
    if b_start <= a_start or b_end <= a_end:
        return None

    # Drop b's start where it realigns query bases a already covers, assuming they matched
    ops = [(int(n), op) for n, op in CIGAR.findall(cigar(b))]
    overlap = a_end - b_start
    t_trim = m_trim = 0
    while overlap > 0 or ops[0][1] in "DN":
        n, op = ops.pop(0)
        used = n if op in "DN" else min(n, overlap)
        if op in "M=X":
            m_trim += used
        if op in "M=XDN":
            t_trim += used
        if op not in "DN":
            overlap -= used
        if used < n:
            ops.insert(0, (n - used, op))

    t_gap = int(b[7]) + t_trim - int(a[8])
    if t_gap < 0 or t_gap > MAX_INTRON:
        return None
    gap = [(max(0, b_start - a_end), "I"), (t_gap, "N")]
    ops = [(int(n), op) for n, op in CIGAR.findall(cigar(a))] + gap + ops
    merged = a[:12]
    merged[2] = str(min(int(a[2]), int(b[2])))
    merged[3] = str(max(int(a[3]), int(b[3])))
    merged[8] = b[8]
    merged[9] = str(int(a[9]) + int(b[9]) - m_trim)
    return merged + ["cg:Z:" + "".join(f"{n}{op}" for n, op in ops if n)]


def join_pieces(records: ty.List[ty.List[str]]) -> ty.List[ty.List[str]]:
    # minimap2 breaks an alignment where a long query insertion stops its chain, leaving pieces too short to pass on their own
    records = sorted(records, key=lambda f: (f[5], f[4], int(f[7])))
    joined = [records[0]]
    for record in records[1:]:
        merged = join(joined[-1], record)
        if merged:
            joined[-1] = merged
        else:
            joined.append(record)
    return joined


def paf_to_psl(fields: ty.List[str]) -> ty.List[ty.Any]:
    q_name, q_size, q_start, q_end, strand, t_name, t_size, t_start, t_end, matches = (
        fields[:10]
    )
    q_size, q_start, q_end, t_start, matches = map(
        int, (q_size, q_start, q_end, t_start, matches)
    )

    # PSL gives minus-strand query positions on the reverse complement, as blat does
    q = q_start if strand == "+" else q_size - q_end
    t = t_start
    sizes, q_starts, t_starts = [], [], []
    aligned = q_num = q_bases = t_num = t_bases = 0
    for length, op in CIGAR.findall(cigar(fields)):
        n = int(length)
        if op in "M=X":
            sizes.append(n)
            q_starts.append(q)
            t_starts.append(t)
            q += n
            t += n
            aligned += n
        elif op == "I":
            q += n
            q_num += 1
            q_bases += n
        elif op in "DN":
            t += n
            t_num += 1
            t_bases += n

    def joined(values):
        return ",".join(map(str, values)) + ","

    return [
        matches,
        aligned - matches,
        0,
        0,
        q_num,
        q_bases,
        t_num,
        t_bases,
        strand,
        q_name,
        q_size,
        q_start,
        q_end,
        t_name,
        int(t_size),
        t_start,
        int(t_end),
        len(sizes),
        joined(sizes),
        joined(q_starts),
        joined(t_starts),
    ]


def write_psl(paf: ty.IO, output: ty.IO):
    pieces = collections.defaultdict(list)
    for line in paf:
        if line.strip():
            fields = line.rstrip("\n").split("\t")
            pieces[fields[0]].append(fields)
    for records in pieces.values():
        for fields in join_pieces(records):
            psl = paf_to_psl(fields)
            output.write("\t".join(map(str, psl)) + "\n")
