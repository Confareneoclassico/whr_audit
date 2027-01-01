# Freeze of protocol version 1.0 and its Zenodo record

The protocol is frozen when its PDF carries the reserved DOI and the date of the freeze, the commit holding it is tagged `prereg-v1.0`, and the Zenodo record is published. The repository is private, so the record is made by manual upload: the GitHub-Zenodo route works only for public repositories and cannot reserve a DOI in advance. The repository stays private until the paper is submitted. The record gives the hash of the tagged commit, so that the content of the repository at the freeze, pilot included, can be verified once it is public.

## Steps

1. Sam: on Zenodo, New upload. Under Digital Object Identifier answer that you do not have one and press "Get a DOI now!". Save the draft without publishing, and send the DOI to Claude.
2. Claude: write the DOI and the date into the protocol, the README, DATA.md and DEVIATIONS.md, build the PDF, commit it with the PDF forced in (`git add -f`), tag the commit `prereg-v1.0`, push commit and tag, and send the files below with their SHA-256 and MD5 and the hash of the tagged commit.
3. Sam: upload the files to the same draft, fill the fields below, publish. Check that the record shows as published, not as a draft.
4. Claude: check through the Zenodo API that the DOI resolves, that the files match their checksums and that the fields are as below.
5. Sam: create the GFS Registry registration with the answers of `gfs_registry_form.md`, attach the frozen PDF, cite the DOI, make it public and submit it.
6. Sam: once the registration has its DOI, add it to the Zenodo record under Related works with the relation "Is referenced by" (a metadata edit, which keeps the DOI).

## Files to upload

`preregistration.pdf` (version 1.0, frozen), `preregistration.tex`, `gfs_registry_form.md`, `README.md`, `DATA.md` and `DEVIATIONS.md`. No code and no data file.

## Fields

Resource type: Publication, Other.

Title: Uncertainty and sensitivity analysis of the World Happiness Report ranking and its six-factor decomposition: preregistered protocol

Creator: Lo Piano, Samuele (ORCID 0000-0002-2625-483X). Affiliations: Gdańsk University of Technology, and Universitat Pompeu Fabra (Barcelona School of Management).

Publication date: the date of the freeze. Version: 1.0. Language: English. Licence: Creative Commons Attribution 4.0 International. Visibility of the files: public.

Description, first paragraph: the abstract of the protocol.

Description, second paragraph: This record holds version 1.0 of the protocol (PDF and LaTeX source), the answers submitted to the Global Flourishing Study Registry, the data registry (DATA.md), the deviations log (DEVIATIONS.md) and the README of the study repository. The repository, which holds the exploratory pilot of 29 November to 1 December 2026 with its outputs, stays private until the paper is submitted. Its state at the freeze is the commit [hash] (tag prereg-v1.0).

Description, third paragraph: Version 1.0 of the protocol was frozen on [date]. At that date wave 3 of the Global Flourishing Study, the files of the European Social Survey and of the joint EVS/WVS dataset, and the WHR country-year panel had not been opened.

Keywords, one per field: World Happiness Report, Cantril ladder, life evaluation, uncertainty analysis, sensitivity analysis, sensitivity auditing, modelling of the modelling process, multiverse analysis, rankings, preregistration, Global Flourishing Study.

Related works: References, 10.17605/OSF.IO/3JTZ8 (DOI, Dataset), the Global Flourishing Study data, whose citation the GFS data agreements require. After step 6 also: Is referenced by, the DOI of the GFS registration.

## Code deposit

Before any confirmatory result is computed, the analysis code goes to a second Zenodo record, published with its files restricted (Zenodo keeps the metadata public). Its description gives the SHA-256 of the code archive and the hash of the commit it comes from, and refers to the protocol's DOI. The files are made public when the paper is submitted.

Done on 15 December 2026: doi:10.5281/zenodo.25232437 (concept doi:10.5281/zenodo.25232436), resource type Software, version 1.0, MIT licence, record public and files restricted, access requests off. The file is `whr_audit_analysis_v1.0.zip` (450,571 bytes, SHA-256 10d51e67c14d14519e747f23ba0a52f5a2ba517d2edb3e150561941ed623c206, MD5 0502e2680f6b237647a36b40da530069), the `git archive` of commit 98bd5485a3c5509bac50ec188207f023437b949d. Related works: is supplement to the protocol (10.5281/zenodo.25015047) and to the GFS registration (10.17605/OSF.IO/WJKER), references the GFS data (10.17605/OSF.IO/3JTZ8). Checked through the API after publication: DOI, access, file size and MD5 as above, and the file list refused to anonymous requests. The same archive, unpacked on Sam's computer, passes the 56 tests. At submission: make the files public, make the repository public and tag the deposited commits.

Version 1.0.1, published by Sam on 15 December 2026 as a new version of the same record: doi:10.5281/zenodo.25233829 (same concept DOI). File `whr_audit_analysis_v1.0.1.zip` (452,693 bytes, SHA-256 d3a212ef6d218843d4f8e93f1586ccdc993ae0f5a1c56ccce23183f6c584a736, MD5 f1c60127b1a1b9ece21ea0748193c96e), the `git archive` of commit cdc3d80783fed8dc62dd2743fd5144890d7d979e, which changes only the ESS readers (DEVIATIONS.md). Same fields as version 1.0 except the version and the description; checked through the API after publication, files restricted.

Version 1.0.2, deposited on 21 December 2026 for the submission of the paper as a new version of the same record: doi:10.5281/zenodo.25482662, reserved before the archive was made so that the README and DEVIATIONS.md could give it. File `whr_audit_analysis_v1.0.2.zip`, the `git archive` of the commit that adds this paragraph, with its checksums in the record's description. Same fields as version 1.0.1 except the version, the date and the description, with the files public and the commit on GitHub as a further related work. On the same day the repository was made public and the files of versions 1.0 and 1.0.1 were made public.

Version 1.0.3, deposited on 1 January 2027 with the submission of the paper as a new version of the same record: doi:10.5281/zenodo.25858820, reserved on the draft before the commit that adds this paragraph, whose `git archive` is the deposited file (`whr_audit_analysis_v1.0.3.zip`, prefix `whr_audit/`). Files public. Added since version 1.0.2: the comparison with the WHR's published ranges of ranks (DEVIATIONS.md, additions outside the protocol), the editions of the paper and the script that writes its self-contained sources. It changes no analysis. Same fields as version 1.0.2 except the version, the date, the description and the creator's affiliation (Gdańsk University of Technology only), with the tree of this commit on GitHub in place of that of version 1.0.2 among the related works.
