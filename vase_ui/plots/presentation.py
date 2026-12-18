"""Prepare print layouts and scientific legends for individual and combined figures."""

from __future__ import annotations

from collections.abc import Iterator
from copy import deepcopy
from dataclasses import dataclass
import textwrap

from matplotlib.artist import Artist
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.figure import Figure
from matplotlib.transforms import Bbox

from . import common


# Widths in inches for Matplotlib. Keep the single-column graphs readable at final size.
COLUMN = 85 / 25.4
WIDTH = {'publication': 180 / 25.4, 'thesis': 165 / 25.4}
_METHODS = {
    'ideogram': 'Each distinct reported site contributes once to its GRCh38 window. '
                'Colour intensity uses a square-root scale. Triangles mark centromere midpoints.',
    'read_depth': 'Total read depth (FORMAT/DP) was counted once per proband carrying an '
                  'alternate allele at each site. The dashed line marks the median.',
    'genotype_quality': 'Genotype quality (FORMAT/GQ) was counted once per proband carrying '
                        'an alternate allele at each site.',
    'allele_balance': 'The alternate read fraction equals ALT depth divided by the sum of REF '
                      'and called ALT depths in REF/ALT heterozygotes. The dashed line marks 0.5.',
    'depth_vs_balance': 'Hexagons group REF/ALT heterozygous calls by read depth and alternate '
                        'read fraction. The dashed line marks equal reference and alternate depth.',
    'qual': 'Each site contributes its maximum reported QUAL. The median uses uncapped scores.',
    'zygosity': 'Each fully called alternate genotype contributes once per proband and site.',
    'variants_per_proband': 'Each distinct site was counted once per affected carrier. Probands '
                            'present on worksheets with no carried variants are included.',
    'recurrence': 'Sites are grouped by the number of affected carriers, including siblings. '
                  'Each site combines all reported ALTs. Site counts use a logarithmic scale.',
    'top_genes': 'An affected carrier contributes once per gene across all reported variants.',
    'inheritance_by_proband': 'Each proband–site observation contributes once. VASE models '
                              'describe search criteria and do not establish inheritance.',
    'annotation_completeness': 'Percentages use all distinct reported sites as the denominator.',
    'variant_type': 'Each alternate allele at a distinct reported site contributes once.',
    'substitutions': 'Ti/Tv is the number of transition alleles divided by the number of '
                     'transversion alleles at distinct single-nucleotide substitutions.',
    'indel_length': 'The length change is ALT length minus REF length in base pairs. '
                    'Negative values indicate deletions and positive values indicate insertions.',
    'predictor_correlation': 'Each coefficient uses raw score directions and sites with values '
                             'for both predictors. The colour scale spans −1 to 1.',
}


def figure_legend(name: str, fig: Figure, missing_depth: int = 0) -> str:
    """Carry the computed summary and the counting rule into the caption."""
    title, note = (text.get_text() for text in fig.texts[:2])
    parts = [part.strip() for part in note.split('·')]
    summary = '. '.join(parts)
    if name == 'read_depth':
        count, median, quartiles = parts
        summary = (f'The median depth across {count} was {median.removeprefix("Median ")} '
                   f'({quartiles.lower()})')
    elif len(parts) == 2 and parts[1].startswith('Median '):
        summary = f'{parts[1]} across {parts[0]}'
    if name in {'consequence', 'impact', 'inheritance', 'clin_sig'}:
        method = ('A site contributes once to each distinct label across transcripts. '
                  'A site can appear in multiple categories.')
    elif name.startswith('gnomad_'):
        method = ('The maximum recorded frequency per site is shown. Positive values are '
                  'binned on a logarithmic scale. The hatched bar counts both recorded zeroes '
                  'and missing frequencies as AF = 0.')
    elif name == 'read_depth':
        method = f"{_METHODS[name]} Calls without usable depth were excluded (n = {missing_depth:,})."
    elif name in _METHODS:
        method = _METHODS[name]
    else:
        rule = 'minimum' if name in {'sift', 'esm1b', 'loeuf'} else 'maximum'
        method = f'Each annotated site contributes its {rule} reported score across transcripts.'
        if name in {'loeuf', 'pli'}:
            method += ' Gene constraint scores are weighted by the number of reported sites.'
    return f'{title}. {summary}. {method}'


class FigureBook(PdfPages):
    """Place the current legend below the figure only on the collated PDF page."""

    legend = ''

    def savefig(self, figure: Figure, **kwargs) -> None:
        if not self.legend:
            return super().savefig(figure, **kwargs)
        width, height = figure.get_size_inches()
        # Add a margin outside the source canvas, preserving plot geometry and editable text.
        font = 8.5
        text = textwrap.fill(f'Figure {self.get_pagecount()+1}. {self.legend}',
                             width=int((width - .5) * 72 / (font * .56)))
        space = .32 + (text.count('\n') + 1) * font * 1.4 / 72
        label = figure.text(.22 / width, -.08 / height, text, va='top', fontsize=font,
                            linespacing=1.25, parse_math=False)
        try:
            bounds = Bbox.from_bounds(0, -space, width, height + space)
            super().savefig(figure, bbox_inches=bounds, **kwargs)
        finally:
            label.remove()


# Each compact graph can occupy a single journal column or half a combined figure.
_SHORT_TITLES = {
    'read_depth': 'Read depth',
    'genotype_quality': 'Genotype quality',
    'allele_balance': 'Allele balance',
    'depth_vs_balance': 'Depth and allele balance',
    'variants_per_proband': 'Variant burden',
    'recurrence': 'Carriers per reported site',
    'variant_type': 'Variant types',
    'zygosity': 'Carrier zygosity',
}
_GROUPS = {
    'sequencing_quality': ('read_depth', 'genotype_quality', 'allele_balance', 'depth_vs_balance'),
    'cohort_characteristics': ('variants_per_proband', 'recurrence', 'variant_type', 'zygosity'),
    'gene_discovery': ('gene_recurrence', 'candidate_filtering'),
    'go_similarity': ('go_top_terms', 'go_top_genes'),
    'humap_validation': ('humap_held_out_genes', 'humap_validation_curve'),
    'go_validation': ('go_held_out_genes', 'go_validation_curve'),
}
_PANEL_NAMES = {name for members in _GROUPS.values() for name in members}


def _compact(name: str, fig: Figure, width: float) -> None:
    """Make a compact chart at print size, keeping contextual statistics in the legend."""
    fig.set_size_inches(width, 2.65)
    title, note = fig.texts[:2]
    title.set(text=_SHORT_TITLES[name], x=.06, y=.90, fontsize=9)
    note.set_visible(False)
    ax = fig.axes[0]
    if name in {'variant_type', 'zygosity'}:
        ax.set_position([.20, .32, .60, .52])
        ax.legend(ax.patches, [t.get_text() for t in ax.legend_.texts], loc='upper center',
                  bbox_to_anchor=(.5, 0), frameon=False, fontsize=7, borderaxespad=0)
        return
    ax.tick_params(labelsize=7)
    ax.xaxis.label.set_fontsize(8)
    ax.yaxis.label.set_fontsize(8)
    if name == 'read_depth':
        ax.legend_.remove()  # The dashed median is defined in the caption.
    ax.set_position([.21, .21, .73, .59])
    if len(fig.axes) > 1:
        # Leave space for the depth-versus-balance colour bar.
        ax.set_position([.21, .21, .50, .59])
        colour = fig.axes[1]
        colour.set_position([.75, .21, .035, .59])
        colour.tick_params(labelsize=6)
        colour.yaxis.label.set_fontsize(7)


class _Panel(Artist):
    """Draw a prepared Matplotlib figure directly on a shared vector or raster canvas."""

    def __init__(self, source: Figure, x: float, y: float, height: float):
        super().__init__()
        self.source = source
        self.x, self.y, self.height = x, y, height

    def draw(self, renderer):
        # Translate the child in physical units at the parent renderer's current DPI.
        # transFigure also includes the extra margin when saving the captioned PDF.
        parent = self.get_figure()
        pos = parent.transFigure.transform((self.x, self.y)) / parent.dpi
        bounds, dpi = self.source.bbox_inches.frozen(), self.source.dpi
        try:
            self.source.dpi = parent.dpi
            self.source.bbox_inches.set(Bbox.from_bounds(*pos, bounds.width, self.height))
            self.source.draw(renderer)
        finally:
            self.source.bbox_inches.set(bounds)
            self.source.dpi = dpi


@dataclass
class Plot:
    figure: Figure
    legend: str


class Presentation:
    """Style figures as they arrive, retaining only those used in print panels."""

    def __init__(self, style: str, missing_depth: int):
        if style != 'standard' and style not in WIDTH:
            raise ValueError(f'Unknown figure style {style!r}')
        self.style = style
        self.missing_depth = missing_depth
        self.panels: dict[str, Plot] = {}

    def prepare(self, fig: Figure, name: str, legend: str | None = None) -> Plot:
        legend = legend or figure_legend(name, fig, self.missing_depth)
        plot = Plot(fig, legend)
        if self.style == 'standard':
            return plot
        if name in _PANEL_NAMES:
            # Compact panel layouts have their own title and legend positions. Preserve
            # the original layout for callers retaining exported Figure references.
            self.panels[name] = Plot(deepcopy(fig), legend) if name in _SHORT_TITLES else plot
        if self.style == 'publication' and name in _SHORT_TITLES:
            _compact(name, fig, COLUMN)
        else:
            fig.set_figwidth(WIDTH[self.style])
            if self.style == 'thesis':
                fig.texts[0].set_fontsize(13)
        return plot

    def combined(self) -> Iterator[tuple[str, Plot]]:
        """Combine available related panels, lettering them consecutively."""
        for group, members in _GROUPS.items():
            names = [name for name in members if name in self.panels]
            if len(names) < 2:
                continue
            width = WIDTH[self.style]
            compact = names[0] in _SHORT_TITLES
            columns = 2 if compact else 1
            entries = [self.panels[name] for name in names]
            for name, item in zip(names, entries):
                if compact:
                    _compact(name, item.figure, (width - .15) / 2)
                    item.figure.texts[0].set_x(.14)
            rows = [entries[n:n + columns] for n in range(0, len(entries), columns)]
            # Compress the vertical whitespace for long wrapped GO terms. Preserve
            # enough row height for the label text even for unusually tall plots.
            total = sum(row[0].figure.get_figheight() for row in rows)
            scale = max(.74, min(1., 9.15 / total))
            height = total * scale
            fig = Figure(figsize=(width, height), facecolor='white')
            caption = []
            y = height
            for row in rows:
                row_height = row[0].figure.get_figheight() * scale
                y -= row_height
                for j, item in enumerate(row):
                    x = j * (width + .15) / columns
                    if compact and len(row) == 1:
                        x = (width - item.figure.get_figwidth()) / 2
                    letter = chr(ord('A') + len(caption))
                    fig.add_artist(_Panel(item.figure, x / width, y / height, row_height))
                    dy = .265 if compact else .32 * scale
                    fig.text((x + .08) / width, (y + row_height - dy) / height,
                             letter, va='baseline', fontsize=11, weight='bold', color=common.TEAL)
                    caption.append(f'({letter}) {item.legend}')
            yield group, Plot(fig, ' '.join(caption))
