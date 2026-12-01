# BIEN-595-Assignment-4

A4.py
- Primary code for data processing of the Pfam database, construction of score matrices, and construction of trees
  
clan_reps.tsv
- PFAM-to-clan reference table

dom2elm.tsv
- Mapping of PFAM domains to ELM IDs

elm2dom.tsv
- Mapping of ELM IDs to PFAM domains

elm_interaction_domains.py
- Script which creates the PFAM domain-to-ELM and ELM-to-domain mappings

elm_interaction_domains.tsv
- Parse information of ELM IDs, PFAM domain IDs, interaction domain descriptions, and interaction domain names.

hhalign_scores.csv
- Score matrix used for the construction of the LMBD tree.

lmbd_tree.nwk
- Tree constructed from LMBD PFAM domains

pfam_clan_tree.nwk
- Tree constructed from all PFAMs sharing a clan with LMBD PFAM domains, separated by clan.

root_scores.csv
- Score matrix used for the construction of the clan tree.
