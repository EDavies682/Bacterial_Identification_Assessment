# Bacterial_Identification_Assessment
Repository for one of my bioinformatics masters assessments. Using provided samples, I will identify distinct taxa present in these samples along with the protein encoded. Fun!

Notes on automation:
Right now, reproducibility is a theme of my pipeline, and so I initially aimed to automate the whole process with smaller scripts called by one main python script in the branch python_main.
I have then further branched out from that to attempt a script to run an NCBI blast search automatically. This is taking a very long time (hours), which is not justified since a direct search on the website gets results in under a minute. In fact, I have not had a successful attempt with either a biopython or bash script, since my patience ran out before anything could complete. I have read that calling NCBI blast with code tends to have wait time issues. Therefore, I am not going to continue with this branch.
Instead, I am going to have the pipeline pause, highlight the directory of the predicted ORFs are, and request the blastp search to be done manually by the user with results placed in either the Data/ or Output/Sequences/ directory.
Following this logic, I notice that around the blastp NCBI search the pipeline reaches a logical break. Therefore, I am going to allow the user to enter additional arguments when running the main script:
1) No argument (default) - Script runs, pauses for NCBI blastp, and continues with resulsts
2) Pipeline runs only first half
3) User provides blastp info and ref ORFs, and only second half of pipeline runs
4) User provides blastp info to start with and whole pipeline runs start to finish without stopping
This might be a little extra. Since there is a deadline, I will work on the first option and add the others if there is time.
