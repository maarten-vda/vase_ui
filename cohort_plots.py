"""Cohort figures from VASE rows before report-specific formatting."""
from collections import Counter, defaultdict
from dataclasses import dataclass, field
import re

import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator

VARIANT = ['chrom', 'pos', 'ref', 'alts']
QC = 'quality_control'
CHAR = 'variant_characteristics'
PRED = 'pathogenicity'
FREQ = 'population_frequency'
COHORT = 'cohort_statistics'
CATEGORIES = (QC, CHAR, PRED, FREQ, COHORT)
INK, TEAL = '#203344', '#126b7b'
COLORS = [TEAL, '#ef963c', '#605298', '#69ae91', '#c44e60', '#587bb6', '#957b52']


def labels(value):
    if pd.isna(value):
        return set()
    return {v.strip() for v in re.split('[&,|]', str(value)) if v.strip() not in ('', '.', '-')}


@dataclass
class Carrier:
    depth: int = None
    quality: float = None
    balance: float = None
    zygosity: str = None
    models: set = field(default_factory=set)
    genes: set = field(default_factory=set)


def carrier_calls(dfs, probands, detailed=True):
    """Each key represents one proband and one variant, across transcript rows."""
    calls = {}
    ids = set(map(str, probands))
    for df in dfs.values():
        samples = [c for c in df if str(c) in ids]
        if not samples or 'FORMAT' not in df or df.empty:
            continue
        gene = 'SYMBOL' if 'SYMBOL' in df else 'Gene'
        columns = VARIANT + ['FORMAT', gene, 'INHERITANCE', *samples]
        for chrom, pos, ref, alts, fmt, symbol, model, *raw in df.reindex(
                columns=columns).itertuples(index=False, name=None):
            fields = str(fmt).split(':')
            if 'GT' not in fields:
                continue
            for sample, value in zip(samples, raw):
                data = dict(zip(fields, str(value).split(':')))
                alleles = re.split(r'[/|]', data.get('GT', '.'))
                if not any(a.isdecimal() and int(a) > 0 for a in alleles):
                    continue
                key = (str(sample), (chrom, pos, ref, alts))
                call = calls.setdefault(key, Carrier())
                if data.get('DP', '').isdecimal():
                    call.depth = int(data['DP'])
                if not detailed:
                    continue
                call.genes.update(labels(symbol))
                call.models.update(labels(model))
                gq = data.get('GQ', '')
                if re.fullmatch(r'\d+(?:\.\d+)?', gq):
                    call.quality = float(gq)
                if len(alleles) == 1:
                    call.zygosity = 'Haploid alternate'
                elif len(alleles) == 2 and all(a.isdecimal() for a in alleles):
                    if alleles[0] == alleles[1]:
                        call.zygosity = 'Homozygous alternate'
                    else:
                        call.zygosity = 'Heterozygous'
                        ad = data.get('AD', '').split(',')
                        # ALT fraction is interpretable here only for REF/ALT calls.
                        alt = max(map(int, alleles))
                        if '0' in alleles and alt < len(ad) and ad[0].isdigit() and ad[alt].isdigit():
                            total = int(ad[0]) + int(ad[alt])
                            if total:
                                call.balance = int(ad[alt]) / total
    return calls


def panel(title, note, height=3.8, left=.15):
    fig = Figure(figsize=(6.6, height), facecolor='white')
    fig.text(.045, 1 - .32 / height, title, fontsize=12, weight='bold')
    fig.text(.045, 1 - .56 / height, note, fontsize=8)
    ax = fig.add_axes([left, .57 / height, .95 - left, 1 - 1.37 / height])
    ax.spines[['top', 'right']].set_visible(False)
    ax.spines[['left', 'bottom']].set_color('#8194a2')
    ax.tick_params(colors=INK)
    ax.set_axisbelow(True)
    return fig, ax


def histogram(values, title, xlabel, unit='Variants', log=False, note=None):
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if not len(values):
        return None
    count = '1 observation' if len(values) == 1 else f'{len(values):,} observations'
    fig, ax = panel(title, note or f'{count}   ·   Median {np.median(values):,.4g}')
    if log:
        values = values[values > 0]
        if not len(values):
            ax.set_axis_off()
            ax.text(.5, .5, 'All recorded frequencies are zero', ha='center', transform=ax.transAxes)
            return fig
        edges = np.geomspace(10 ** min(-1, np.floor(np.log10(values.min()))), 1, 36)
        ax.set_xscale('log')
    elif np.all(values == np.floor(values)) and np.ptp(values) <= 60:
        edges = np.arange(values.min(), values.max() + 2) - .5
        if np.ptp(values) <= 10:
            ax.set_xticks(edges[:-1] + .5)
    else:
        edges = min(50, max(5, int(np.sqrt(len(values)))))
    ax.hist(values, bins=edges, color=TEAL, edgecolor='white', lw=.35)
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax.grid(axis='y', color='#e0e7ed', lw=.6)
    ax.set(xlabel=xlabel, ylabel=unit)
    return fig


def categories(counts, title, unit='Variants', pie=False, limit=20):
    if not counts:
        return None
    items = sorted(counts.items(), key=lambda item: (-item[1], item[0]))
    note = '1 category' if len(items) == 1 else f'{len(items):,} categories'
    if len(items) > limit:
        note += f'   ·   Showing the top {limit}'
        items = items[:limit]
    names, values = zip(*items)
    names = [str(n).replace('_', ' ') for n in names]
    if pie:
        fig, ax = panel(title, f'{sum(values):,} {unit.lower()}', left=.04)
        ax.set_position([.04, .035, .44, .77])
        wedges, _ = ax.pie(values, colors=COLORS, wedgeprops={'edgecolor': 'white', 'linewidth': 1})
        legend = [f'{n}   {v:,} ({v / sum(values):.1%})' for n, v in zip(names, values)]
        ax.legend(wedges, legend, frameon=False, loc='center left', bbox_to_anchor=(1, .5))
    else:
        fig, ax = panel(title, note, height=max(3, 1.65 + .25 * len(items)), left=.405)
        ax.barh(range(len(values)), values, color=TEAL, height=.7)
        ax.set_yticks(range(len(names)), [n if len(n) <= 33 else n[:32] + '…' for n in names])
        ax.invert_yaxis()
        ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=5))
        ax.grid(axis='x', color='#e0e7ed', lw=.6)
        ax.set_xlabel(unit)
    return fig


def variant_types(variants):
    types, substitutions, lengths = Counter(), Counter(), []
    for ref, alts in variants[['ref', 'alts']].itertuples(index=False, name=None):
        ref = str(ref).upper()
        for alt in str(alts).upper().split(','):
            alt = alt.strip()
            if not re.fullmatch('[ACGT]+', ref) or not re.fullmatch('[ACGT]+', alt):
                types['Other'] += 1
            elif len(ref) != len(alt):
                lengths.append(len(alt) - len(ref))
                types['Insertion' if len(alt) > len(ref) else 'Deletion'] += 1
            elif len(ref) == 1 and ref != alt:
                types['SNV'] += 1
                substitutions['Transition' if ref + alt in ('AG', 'GA', 'CT', 'TC') else 'Transversion'] += 1
            else:
                types['Other'] += 1
    return types, substitutions, lengths


# Per-variant reduction for multiple transcript annotations.
SCORES = {
    'CADD PHRED': ['CADD_PHRED', 'CADD_PHRED_score'],
    'AlphaMissense': ['AlphaMissense_score', 'AlphaMissense'],
    'REVEL': ['REVEL', 'REVEL_score'],
    'SpliceAI': ['SpliceAI_pred_DS_' + k for k in ('AG', 'AL', 'DG', 'DL')],
    'ESM1b': ['ESM1b_score', 'ESM1b'],
    'VARITY-R': ['VARITY_R_score', 'VARITY_R'],
    'SIFT': ['SIFT', 'SIFT_score'],
    'PolyPhen': ['PolyPhen', 'PolyPhen_score', 'Polyphen2_HVAR_score'],
    'LOEUF': ['LOEUF', 'oe_lof_upper'],
    'pLI': ['pLI'],
    'QUAL': ['qual'],
    'gnomAD exomes': ['gnomADe_AF', 'gnomAD exomes AF'],
    'gnomAD genomes': ['gnomADg_AF', 'gnomAD genomes AF'],
}


def numbers(value):
    for item in re.split('[&,|]', str(value)):
        if '(' in item:
            item = item.rsplit('(', 1)[1].rstrip(')')
        try:
            number = float(item)
        except ValueError:
            continue
        if np.isfinite(number):
            yield number


def score_table(rows):
    columns = {str(c).lower(): c for c in rows}
    result = {}
    for name, aliases in SCORES.items():
        fields = [columns[c.lower()] for c in aliases if c.lower() in columns]
        reducer = min if name in ('SIFT', 'ESM1b', 'LOEUF') else max
        if fields:
            values = [reducer((n for cell in row for n in numbers(cell)), default=np.nan)
                      for row in rows[fields].itertuples(index=False, name=None)]
        elif name == 'SpliceAI' and 'SpliceAI' in rows:
            values = [max((n for record in str(cell).split(',') for token in record.split('|')[2:6]
                           for n in numbers(token)), default=np.nan) for cell in rows['SpliceAI']]
        else:
            continue
        series = pd.Series(values, index=rows.index)
        if name.startswith('gnomAD'):
            series = series.where(series.between(0, 1))
        if series.notna().any():
            grouped = series.groupby(level=0)
            result[name] = grouped.min() if reducer is min else grouped.max()
    return pd.DataFrame(result)


def correlation(scores):
    scores = scores.drop(columns=['QUAL', 'gnomAD exomes', 'gnomAD genomes'], errors='ignore')
    # pandas' Spearman implementation handles ties and pairwise missing values.
    matrix = scores.corr(method='spearman', min_periods=3)
    matrix = matrix.dropna(how='all').dropna(axis=1, how='all')
    if len(matrix) < 2 or matrix.count().max() < 2:
        return None
    fig, ax = panel('Predictor correlations', 'Spearman ρ   ·   Pairwise complete variants (minimum 3)   ·   Blank cells lack data or variation', 5.8, .2)
    ax.set_position([.21, .205, .61, .635])
    im = ax.imshow(matrix, cmap='RdBu_r', vmin=-1, vmax=1)
    ax.set_xticks(range(len(matrix)), matrix.columns, rotation=45, ha='right')
    ax.set_yticks(range(len(matrix)), matrix.columns)
    for (i, j), r in np.ndenumerate(matrix.to_numpy()):
        if np.isfinite(r):
            ax.text(j, i, f'{r:.2f}', ha='center', va='center', fontsize=7,
                    color='white' if abs(r) > .55 else INK)
    fig.colorbar(im, ax=ax, fraction=.05, pad=.05)
    return fig


def inheritance_stack(by_sample):
    if not any(by_sample.values()):
        return None
    models = sum(by_sample.values(), Counter()).most_common(6)
    samples = sorted(by_sample, key=lambda s: (-sum(by_sample[s].values()), s))
    fig, ax = panel('Variants by proband and VASE model',
                    'Probands ranked by variant count   ·   Multiple models per call grouped together', 4.5)
    ax.set_position([.14, .14, .81, .54])
    bottom = np.zeros(len(samples))
    for i, name in enumerate([m for m, _ in models] + ['Other models']):
        if i == len(models):
            heights = [sum(by_sample[s].values()) - bottom[j] for j, s in enumerate(samples)]
        else:
            heights = [by_sample[s][name] for s in samples]
        if any(heights):
            ax.bar(np.arange(1, len(samples) + 1), heights, bottom=bottom, width=.92,
                   color=COLORS[i], label=name.replace('_', ' ')[:28], rasterized=len(samples) > 500)
            bottom += heights
    ax.set(xlabel='Proband rank', ylabel='Variants', xlim=(.5, len(samples) + .5))
    if len(samples) <= 10:
        ax.set_xticks(range(1, len(samples) + 1))
    else:
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax.legend(loc='lower left', bbox_to_anchor=(0, 1), frameon=False, ncol=2, fontsize=7)
    return fig


def additional_figures(dfs, calls, probands):
    """Yield figures individually so completed pages can be released."""
    present = {str(c) for df in dfs.values() for c in df} & set(map(str, probands))
    by_sample = {s: Counter() for s in present}
    carriers, zygosity = Counter(), Counter()
    genes = defaultdict(set)
    qualities, balances, paired = [], [], []
    for (sample, variant), call in calls.items():
        carriers[variant] += 1
        for gene in call.genes:
            genes[gene].add(sample)
        model = 'Multiple models' if len(call.models) > 1 else next(iter(call.models), 'Unannotated')
        by_sample[sample][model] += 1
        if call.zygosity:
            zygosity[call.zygosity] += 1
        if call.quality is not None:
            qualities.append(call.quality)
        if call.balance is not None:
            balances.append(call.balance)
            if call.depth is not None:
                paired.append((call.depth, call.balance))
    yield QC, 'genotype_quality', histogram(qualities, 'Genotype quality', 'GQ', 'Carrier calls')
    yield QC, 'allele_balance', histogram(balances, 'Allele balance in REF/ALT heterozygotes',
                                          'Alternate fraction of ref + called alt reads', 'Carrier calls')
    if paired:
        fig, ax = panel('Read depth and allele balance', f'{len(paired):,} REF/ALT heterozygous calls')
        x, y = zip(*paired)
        mesh = ax.hexbin(x, y, gridsize=38, mincnt=1, bins='log', cmap='viridis',
                         extent=(0, max(1, max(x)) * 1.03, 0, 1))
        ax.set(xlabel='Read depth (×)', ylabel='Alternate allele fraction', ylim=(-.03, 1.03))
        if mesh.get_array().max() > 1:
            fig.colorbar(mesh, ax=ax, label='Calls per hexagon')
        yield QC, 'depth_vs_balance', fig
    yield CHAR, 'zygosity', categories(zygosity, 'Zygosity of alternate calls', 'Carrier calls', pie=True)
    if calls:
        yield COHORT, 'variants_per_proband', histogram(
            [sum(c.values()) for c in by_sample.values()], 'Variant burden', 'Variants per proband', 'Probands')
        yield COHORT, 'recurrence', histogram(list(carriers.values()), 'Variant recurrence', 'Carrier probands per variant')
        yield COHORT, 'top_genes', categories({g: len(s) for g, s in genes.items()},
                                              'Genes by number of carrier probands', 'Distinct probands')
        if any(c.models for c in calls.values()):
            yield COHORT, 'inheritance_by_proband', inheritance_stack(by_sample)

    # Avoid concatenating sparse family-specific sample columns.
    annotations = {'Consequence': 'Molecular consequence', 'IMPACT': 'VEP impact',
                   'INHERITANCE': 'VASE inheritance model', 'CLIN_SIG': 'ClinVar clinical significance'}
    wanted = {s.lower() for aliases in SCORES.values() for s in aliases}
    wanted.update(c.lower() for c in [*VARIANT, *annotations, 'SpliceAI'])
    rows = pd.concat([df[[c for c in df if str(c).lower() in wanted]]
                      for df in dfs.values()], ignore_index=True)
    if rows.empty:
        return
    rows.index = rows.groupby(VARIANT, dropna=False, sort=False).ngroup()
    unique = rows[~rows.index.duplicated()]
    types, substitutions, lengths = variant_types(unique)
    yield CHAR, 'variant_type', categories(types, 'Variant types', 'Alternate alleles', pie=True)
    yield CHAR, 'substitutions', categories(substitutions, 'Single-nucleotide substitutions', 'SNV alleles')
    yield CHAR, 'indel_length', histogram(lengths, 'Indel length', 'Length change (bp)', 'Alternate alleles')
    completeness = {}
    for col, title in annotations.items():
        if col not in rows:
            continue
        pairs = {(idx, label) for idx, value in rows[col].items() for label in labels(value)}
        counts = Counter(label for _, label in pairs)
        completeness[title] = 100 * len({idx for idx, _ in pairs}) / len(unique)
        yield CHAR, col.lower(), categories(counts, title, 'Distinct variants per label')

    scores = score_table(rows)
    for name, series in scores.items():
        values = series.dropna().to_numpy()
        completeness[name] = 100 * len(values) / len(unique)
        slug = name.lower().replace(' ', '_').replace('-', '_')
        if name.startswith('gnomAD'):
            note = (f'{len(values):,} annotated variants   ·   {sum(values == 0):,} zero frequencies   ·   '
                    f'{len(unique) - len(values):,} missing')
            yield FREQ, slug, histogram(values, name, 'Allele frequency (log scale)', log=True, note=note)
        elif name == 'QUAL':
            yield QC, slug, histogram(values, 'Variant quality', name)
        else:
            yield PRED, slug, histogram(values, name, 'Score')
    yield PRED, 'predictor_correlation', correlation(scores)
    if completeness:
        fig = categories(completeness, 'Annotation completeness', 'Variants annotated (%)', limit=len(completeness))
        fig.axes[0].set_xlim(0, 100)
        yield COHORT, 'annotation_completeness', fig
