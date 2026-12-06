# Data sources

This study combined published genetic-association evidence with publicly available genomic, transcriptomic, functional-annotation, pathway and protein-interaction resources to assess seven preselected candidate genes for female fertility traits in dairy cattle.

## Reference genome and gene annotation

- **Reference assembly:** ARS-UCD2.0 cattle reference genome, accession GCA_002263795.4.
- **Ensembl:** Gene, transcript, protein and genomic annotations obtained using Ensembl Release 116.
- **Ensembl Variation:** Candidate-gene variants retrieved using Ensembl Variation Release 116.
- **Variant Effect Predictor (VEP):** Functional consequences annotated using VEP Release 116, including SIFT predictions for missense variants.
- **NCBI Gene:** Gene records and identifiers used for candidate-gene identity reconciliation and annotation.

## Published fertility GWAS evidence

Four published studies provided GWAS evidence for assessing overlap between reported fertility-associated signals and the seven candidate genes and their 10 kb flanking regions:

1. Prakapenka et al. (2023): Age at first calving (AFC).
2. Atashi et al. (2020): Calving interval (CI).
3. Minozzi et al. (2013): Calving interval (CI).
4. Nayeri et al. (2016): Days open (DO).

Coordinates reported on UMD3.1 were converted to ARS-UCD2.0 using UCSC LiftOver version 479 and the UMD3.1-to-ARS-UCD2.0 chain file. Prakapenka et al. (2023) reported coordinates on ARS-UCD1.2, which were retained as described in the manuscript.

Calving-to-first-service (CTFS) records were treated as supporting reproductive evidence and were not classified as CI or DO.

## Gene-expression resource

- **NCBI Gene Expression Omnibus (GEO):** Dataset GSE74076, containing RNA-sequencing data from endometrium and corpus luteum tissues of Holstein cows with high and low genetic merit for fertility.

The two tissues were analysed separately using R and edgeR.

## Functional annotation and pathway resources

- **Gene Ontology (GO):** Functional annotations retrieved through Ensembl cross-references. QuickGO was used to recover namespace classifications for existing GO identifiers.
- **Kyoto Encyclopedia of Genes and Genomes (KEGG):** Candidate-gene pathway associations retrieved through the KEGG REST API using the Bos taurus organism code `bta`.
- **Reactome:** Pathway associations obtained using the Ensembl-to-Reactome mapping resource, including `Ensembl2Reactome_All_Levels`, and corresponding pathway metadata. The download date was not recorded in the available study documentation.

## Protein-interaction resource

- **STRING:** STRING version 12.0, Bos taurus (NCBI taxon ID 9913). The analysis used the physical interaction links resource, `9913.protein.physical.links.detailed.v12.0`.

Protein-interaction evidence was treated as supporting molecular context, not as direct genetic association evidence for AFC, CI or DO.

## Data access and attribution

The original databases, public datasets and publications remain the authoritative sources for the underlying records. Users reproducing the analyses should consult the relevant database documentation, dataset accessions, publication details and resource versions.

Original datasets and publications should be cited where their records are reused. The inclusion of a database as a resource does not imply that every record retrieved from it represents direct evidence of association with female fertility traits.
