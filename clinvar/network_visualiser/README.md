# ClinVar network explorer (test page)

A standalone page to try out the network view before it moves into Gen2Phen. Search a disease,
a gene or a variant; the page draws it in the centre with everything linked to it in ClinVar.

| you search | it links to | when they share | source |
|---|---|---|---|
| disease (name or MedGen CUI) | diseases | a P/LP variant, or a gene (toggle) | 1.4's disease pairs |
| gene (symbol) | genes | a disease | 1.3's gene × disease edges |
| variant (HGVS name, protein change or AlleleID) | variants | a disease | 1.3's allele × disease edges |

### Links to another kind

"Links to" switches what the centre connects to. It starts on the centre's own kind (disease →
diseases) and resets to it whenever the centre changes kind; Back restores the earlier choice.
All cross-kind views need the variant file.

| centre → | line width (and ranking) | circle size |
|---|---|---|
| disease → genes | the disease's P/LP variants in that gene | diseases the gene is linked to |
| gene → diseases | the gene's P/LP variants linked to that disease | the disease's P/LP variants |
| disease → variants, gene → variants | equal; ranked by how many diseases each variant has | diseases the variant is linked to |
| variant → diseases | equal; ranked by the disease's P/LP variant count | the disease's P/LP variants |
| variant → genes | how many of the variant's diseases the gene is linked to; its own gene is teal, the rest ochre | diseases the gene is linked to |

In these views, "Links between neighbours" leaves out the centre's own diseases, which every
neighbour shares. The side panel's "show as graph" link switches to the kind listed under it.

Open `index.html` in a browser. It works straight from disk; no server needed.

## Rebuild the data

```
python scripts/build_disease_explorer_data.py   # from clinvar_pipeline/, repo-root .venv, ~13 s
```

It writes two files:

- `network_data.js` (3.5 MB, loaded at start): diseases, the disease pairs, and the 5,589 valid
  gene symbols with their diseases.
- `variants_data.js` (22.8 MB, loaded on the first search or a variant link): the 286,393
  alleles with name, gene, type, significance and diseases.

Gene–gene and variant–variant pairs are **not** precomputed. One disease alone holds 24,065
alleles, so the variant pair list would run to hundreds of millions of rows. The browser walks
centre → its diseases → their members for the one item on screen. Each item's total link count
is computed in the build script and checked against what the browser finds.

| input | used for |
|---|---|
| `data/interim/cui_names.parquet` (Status = kept) | disease names, category, P/LP allele count |
| `data/processed/disease_by_gene.parquet` | gene count per disease |
| `data/interim/disease_pairs_{variant,gene}.parquet` (1.4) | disease links: shared count and Jaccard |
| `data/processed/disease_projection_degree_{variant,gene}.parquet` | total links per disease (cross-checked against the pairs) |
| `data/processed/disease_modules_{variant,gene}_jaccard.parquet` (1.5) | Leiden module, for the disease colour |
| `data/interim/bipartite_edges_gene.parquet` (1.3) | gene → diseases |
| `data/processed/variant_by_gene.parquet` | P/LP variant count per gene |
| `data/interim/linked_variants.parquet` (1.1) | allele → diseases, name, gene, type, significance |

## What the picture encodes

- **Line width:** number of shared variants, genes or diseases, square-root scale.
- **Circle size:** the item's total number of links, log scale. Circles shrink when more than 80
  are on screen.
- **Distance from the centre:** shorter for a higher Jaccard overlap, scaled over the range of the
  items on screen (a hub's overlaps are all small, so an absolute scale would draw one ring).
- **Colour:** green = the centre. Diseases: teal = same Leiden module as the centre, ochre = a
  different one. Variants: teal = same gene as the centre, ochre = a different gene (`-` and
  region descriptions never count as a gene). Genes: one colour, teal (genes have no module). The interface
  and the node colours follow Gen2phen's tokens; the node set passes the colour-blind checks.
- **Hubs** are capped at the top N links (slider, 5 to 200), ranked by shared count, then Jaccard,
  then same group, then ID. Ties are common: 71% of alleles are linked to exactly one disease, so
  a variant's neighbours often all share exactly one. The status line says when a tie is cut.
- **Links between neighbours** adds the dashed links among the items on screen, capped at the
  1,500 strongest; the status line says when the cap applies.
- **Tooltip** names what the pair shares (first three, then "+n more").
- The side panel lists the selected item's genes or diseases as buttons, to jump between kinds.
- **Download CSV** (above the table) saves exactly the rows the table shows, with its column
  headings plus the ID and the grey detail line. The file name records what produced it: the
  selected item's ID and name, what it links to, the layer (disease → disease only) and the Top N,
  e.g. `clinvar_disease-C0878544_Cardiomyopathy_linked-diseases_via-shared-variants_top-40.csv`.
  It is UTF-8 with a BOM, so Excel opens names correctly.

The URL hash keeps the state: `#disease:C0878544&layer=variant&top=40`, `#gene:BRCA2&top=40`,
`#variant:15041`, plus `&to=gene` (or `disease`, `variant`) for a cross-kind view. The older `#C0878544&layer=…` form still works.

## Moving it into Gen2Phen

All data access in `app.js` goes through `search`, `getItem`, `getNeighbours` and
`sharedBetween`. Replace their bodies with calls to a Django JSON endpoint and drop the two data
files; the drawing code does not change. The 22.8 MB variant file is fine for a test page but
should become a server-side query there. D3 v7.9.0 is vendored in `vendor/`, so the page has no
CDN dependency.
