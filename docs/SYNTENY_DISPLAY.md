# Readable classic synteny

The restored viewer uses one compact baseline per genome, following the original
gene-cluster overview. Annotation is filled and Tiberius alternatives are lightly
outlined on the same baseline. It draws gene spans, without CDS/exon blocks.
GFF gene boundaries are used for annotation when a unique saved feature exists.
Each predicted model retains its own coordinates; distinct predictions are never
combined into an artificial long arrow.

New reports default to Fit each locus, so a narrow focal interval cannot hide
context in the other rows. Every locus has its own native kb ruler, with the selected interval centered in
the same visual column. Asymmetric saved windows stay clipped to their real
bounds. Captions fit within their own column; full names remain on hover. Shared kb
scale remains available and uses the selected locus to set one bp-to-pixel ratio;
zoom out for wider context. The caption shows the focused neighborhood span.
Gaps of 100 kb or more to a supplied coding GFF neighbor are marked with exact
distances on hover. Without coding GFF features, the caption says so.

Names use at most two short lanes above the gene baseline. The viewer hides a
name if its text box cannot fit without overlap; full names and original models
remain available on hover or click. Gene positions do not move to make room for
names. Saved protein correspondences are thin transparent colored curves, with
no filled ribbons. Hover highlights the corresponding path.

Each correspondence is threaded once through the displayed rows as one
nonbranching path, rather than a fan of every pairwise arc. A displayed gene
belongs to at most one path, with at most one member from a row. Isoform matches
between the same displayed genes do not duplicate the path. Each step keeps its
own saved protein evidence; the presentation does not approve an orthology
group. Competing alternatives remain in the pair details. Unresolved paths and
direct steps over rows without an assigned member are dashed; those gaps do not
imply a gene in an intervening row.

Query reference loci remain visible when synteny is filtered to the genomic
models kept in the alignment/tree. Bind a reference source only by an exact
saved protein SHA-256 in the same source species and one prepared locus. Label
those rows `Ref`; showing their context never changes the target model choices
or adds a genomic model to the alignment. A locus serving both roles appears
once. Protein references without a unique prepared genomic context are listed
explicitly, rather than silently disappearing or receiving another species'
neighborhood.

The DOM regression check covers fixed row spacing, absence of CDS geometry and
filled ribbons, native bp-to-pixel geometry, label collisions and unchanged
review decisions. Scientific data and manual decisions remain separate from
presentation changes.

The comparison notice and pair inspection table include all displayed row pairs,
including blocks that do not contain the focal row. Arrow and path colors come
from the same displayed chain. Opening a view never changes saved evidence,
model choices, an alignment, a tree, or the numerical S score.

Run `node tests/stage2_synteny_all_rows.cjs` for the common UI regression. The
standard `npm test` command includes this check. Native prepared reports can be
checked read-only with `node tests/synteny_native_audit.cjs targets.json`; the
manifest declares report candidates and hashes of protected native files.
