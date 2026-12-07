"""Read the IAS-USA 2025 mutation figures and recover each mutation's major/minor status.

Each drug's block prints a row of codon numbers, the consensus residue above it and the mutant
residues stacked below. The legend on page 458 says mutations are "designated as major (bold) or
minor (not bold)", and the typography carries it: Frutiger-Black / -BlackCn for major,
Frutiger-Light / -LightCn for minor. Nothing else in the repo records that distinction.

Columns are anchored on the CONSENSUS row, which prints exactly one residue per codon and is
the only row guaranteed to have that property. Two other ways of finding the columns both fail:
grouping digits by their x gap merges tightly set numbers, because 210/215/219 are spaced with
the same gap as the digits inside one number, and assigning each digit to its nearest letter
column splits three-digit numbers, because 118 is wider than the letter above it. Instead the
digits of a codon row are partitioned into one contiguous group per consensus letter, by the
split that puts each group's centre closest to its column -- a short dynamic program.
"""
import re
from collections import defaultdict
import pdfplumber, pandas as pd

PDF = 'references/IAS-USA_2025_drug_resistance_mutations_TopAntivirMed_33-2-457.pdf'
GENE_HEADERS = {'REVERSE TRANSCRIPTASE': 'RT', 'PROTEASE': 'PR', 'INTEGRASE': 'IN'}
OTHER_HEADERS = ('CAPSID', 'ENVELOPE')


def rows_of(chars, tol=1.6):
    out = defaultdict(list)
    for c in sorted(chars, key=lambda c: c['top']):
        for key in out:
            if abs(key - c['top']) <= tol:
                out[key].append(c); break
        else:
            out[c['top']].append(c)
    return {k: sorted(v, key=lambda c: c['x0']) for k, v in sorted(out.items())}


def mid(c):
    return (c['x0'] + c['x1']) / 2


def is_bold(c):
    """Major mutations are set heavy. The condensed columns use Frutiger-Black/-BlackCn and the
    wider right-hand ones plain Frutiger-Bold, so both families count as bold."""
    return 'Black' in c['fontname'] or 'Bold' in c['fontname']


def assign_digits(digits, cx, max_len=3):
    """Partition ordered digits into one contiguous group per column, centres closest to cx.

    dp[j][i] = best cost for placing the first j columns using the first i digits.
    """
    m, n = len(digits), len(cx)
    if m < n:
        return None
    INF = float('inf')
    dp = [[INF] * (m + 1) for _ in range(n + 1)]
    back = [[None] * (m + 1) for _ in range(n + 1)]
    dp[0][0] = 0.0
    for j in range(1, n + 1):
        for i in range(j, m + 1):
            for k in range(max(j - 1, i - max_len), i):
                if dp[j - 1][k] == INF:
                    continue
                grp = digits[k:i]
                c = (grp[0]['x0'] + grp[-1]['x1']) / 2
                cost = dp[j - 1][k] + abs(c - cx[j - 1])
                if cost < dp[j][i]:
                    dp[j][i] = cost
                    back[j][i] = k
    if dp[n][m] == INF:
        return None
    out, i = [], m
    for j in range(n, 0, -1):
        k = back[j][i]
        out.append(int(''.join(d['text'] for d in digits[k:i])))
        i = k
    return out[::-1]


def extract():
    recs, audit = [], []
    with pdfplumber.open(PDF) as pdf:
        for pno in (5, 6):
            page = pdf.pages[pno]
            # the dingbat marking the 69 insertion has to come through with the Frutiger text,
            # or that block loses a column and its codon numbers run together
            chars = [c for c in page.chars
                     if ('Frutiger' in c['fontname'] or 'Dingbat' in c['fontname'])
                     and c['size'] >= 5.0]
            R = rows_of(chars)
            tops = list(R)

            section = []
            for t, row in R.items():
                txt = ''.join(c['text'] for c in row).upper()
                for key, gene in GENE_HEADERS.items():
                    if f'MUTATIONS IN THE {key} GENE' in txt:
                        section.append((t, gene))
                if any(f'MUTATIONS IN THE {h} GENE' in txt for h in OTHER_HEADERS):
                    section.append((t, None))
            section.sort()

            def gene_at(top):
                g = None
                for t, name in section:
                    if t <= top:
                        g = name
                return g

            # a codon row is one with at least four digits set in the condensed figure font.
            # Counting digits as a FRACTION of the row fails: the drug name shares the row, so
            # "Abacavir 65 74 115 184" is 10 digits in 18 characters and was being discarded.
            codon_tops = [t for t, row in R.items()
                          if sum(c['text'].isdigit() and 'Cn' in c['fontname'] for c in row) >= 4]

            for ci, t in enumerate(codon_tops):
                gene = gene_at(t)
                if gene is None:
                    continue
                nxt = codon_tops[ci + 1] if ci + 1 < len(codon_tops) else t + 60
                digits = [c for c in R[t] if c['text'].isdigit()]
                if len(digits) < 4:
                    continue
                left = min(c['x0'] for c in digits)

                # the consensus row directly above gives one letter per codon: the columns
                above = [tt for tt in tops if t - 8 < tt < t - 1]
                if not above:
                    continue
                # the 69-insertion row anchors its middle column on a dingbat rather than a
                # residue, so that glyph counts as a column and its mutants are not recorded
                wt_chars = [c for c in R[above[-1]]
                            if ((re.fullmatch(r'[A-Z]', c['text']) and c['size'] <= 6.5)
                                or 'Dingbat' in c['fontname'])
                            and c['x1'] > left - 3]
                if not wt_chars:
                    continue
                cx = [mid(c) for c in wt_chars]
                wt = {j: (c['text'] if re.fullmatch(r'[A-Z]', c['text']) else '')
                      for j, c in enumerate(wt_chars)}
                nums = assign_digits(digits, cx)
                if nums is None:
                    audit.append((gene, t, None, len(wt)))
                    continue
                codon = dict(enumerate(nums))

                def col_of(c):
                    m = mid(c)
                    j = min(range(len(cx)), key=lambda k: abs(cx[k] - m))
                    return j if abs(cx[j] - m) <= 3.0 else None
                for tt in tops:
                    # stop short of the NEXT block's consensus row, which sits about six points
                    # above its codon row; including it invented a mutation in every column
                    if not (t + 1 < tt < nxt - 9):
                        continue
                    for c in R[tt]:
                        # the residues are 5.8-6.1 pt; the section headers that follow a block
                        # are 7.9 pt and were being read as mutations. Size separates them,
                        # where font family does not -- the right-hand NNRTI columns are set in
                        # plain Frutiger-Bold rather than the condensed face used elsewhere.
                        if (not re.fullmatch(r'[A-Z]', c['text']) or c['size'] > 6.5
                                or c['x1'] <= left - 2):
                            continue
                        j = col_of(c)
                        if j is None or j not in codon or not wt.get(j):
                            continue      # no residue above this column: the insertion marker
                        if c['text'] == wt[j]:
                            continue      # a letter equal to its own consensus is not a mutation
                        recs.append(dict(gene=gene, position=codon[j], wildtype=wt[j],
                                         mutant=c['text'], major=int(is_bold(c)),
                                         block=f"{gene}:{t:.0f}"))
                audit.append((gene, t, [codon.get(j) for j in range(len(cx))], len(wt)))
    return pd.DataFrame(recs), audit


if __name__ == '__main__':
    T, audit = extract()
    print(f"{len(T)} letter placements, "
          f"{T.drop_duplicates(['gene','position','mutant']).shape[0]} distinct gene/position/mutant\n")
    for gene, t, cols, nwt in audit:
        print(f"  {gene} block@{t:>6.1f}  wt {nwt:>2}  codons: {cols}")
    T.to_csv('/tmp/ias_raw.csv', index=False)
