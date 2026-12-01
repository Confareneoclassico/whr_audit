# Freeze of protocol version 1.0 and its Zenodo record

The protocol is frozen when its PDF carries the reserved DOI and the date of the freeze, the commit holding it is tagged `prereg-v1.0`, and the Zenodo record is published. The repository is private, so the record is made by manual upload: the GitHub-Zenodo route works only for public repositories and cannot reserve a DOI in advance.

## Steps

1. Sam: on Zenodo, New upload. Under Digital Object Identifier answer that you do not have one and press "Get a DOI now!". Save the draft without publishing, and send the DOI to Claude.
2. Claude: write the DOI and the date into the protocol, the README, DATA.md and DEVIATIONS.md, build the PDF, commit it with the PDF forced in (`git add -f`), tag the commit `prereg-v1.0`, push commit and tag, and build the upload folder below with the SHA-256 and MD5 of each file.
3. Sam: upload the files to the same draft, fill the fields below, publish. Check that the record shows as published, not as a draft.
4. Claude: check through the Zenodo API that the DOI resolves, that the files match their checksums and that the fields are as below.
5. Sam: create the GFS Registry registration with the answers of `gfs_registry_form.md`, attach the frozen PDF, cite the DOI, make it public and submit it.
6. Sam: once the registration has its DOI, add it to the Zenodo record under Related works with the relation "Is referenced by" (a metadata edit, which keeps the DOI).

## Files to upload

`preregistration.pdf` (version 1.0, frozen), `preregistration.tex`, `gfs_registry_form.md`, `README.md`, `DATA.md`, `DEVIATIONS.md`, and `whr_audit-prereg-v1.0.zip` (git archive of the tag, with the pilot scripts and outputs, without any data file). Leaving out the archive keeps the repository's content private until publication, but then the pilot can be checked only through Appendix A.

## Fields

Resource type: Publication, Other.

Title: Uncertainty and sensitivity analysis of the World Happiness Report ranking and its six-factor decomposition: preregistered protocol

Creator: Lo Piano, Samuele (ORCID 0000-0002-2625-483X). Affiliations: Gdańsk University of Technology, and Universitat Pompeu Fabra (Barcelona School of Management).

Publication date: the date of the freeze. Version: 1.0. Language: English. Licence: Creative Commons Attribution 4.0 International. Access: public.

Description, first paragraph: the abstract of the protocol.

Description, second paragraph: This record holds version 1.0 of the protocol (PDF and LaTeX source), the answers submitted to the Global Flourishing Study Registry, the data registry (DATA.md), the deviations log (DEVIATIONS.md), the README of the study repository and an archive of that repository at the tag prereg-v1.0, which contains the exploratory pilot of 29 November to 1 December 2026 with its outputs and no data file.

Description, third paragraph: Version 1.0 of the protocol was frozen on [date]. At that date wave 3 of the Global Flourishing Study, the files of the European Social Survey and of the joint EVS/WVS dataset, and the WHR country-year panel had not been opened.

Keywords, one per field: World Happiness Report, Cantril ladder, life evaluation, uncertainty analysis, sensitivity analysis, sensitivity auditing, modelling of the modelling process, multiverse analysis, rankings, preregistration, Global Flourishing Study.

Related works: References, 10.17605/OSF.IO/3JTZ8 (DOI, Dataset), the Global Flourishing Study data, whose citation the GFS data agreements require. After step 6 also: Is referenced by, the DOI of the GFS registration.
