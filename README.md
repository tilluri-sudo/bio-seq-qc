This page will instruct how to add and analyze new genes to the program.

What is needed for it to work: The project set up, with Python and Git installed, an internet connection and an email address, an NCBI mRNA accession number with its version (ex. NM_005228.5), and a short gene name without spaces (ex. EGFR)

Note: Replace "GENE_1,ACCESSION_1","GENE_2,ACCESSION_2" with the specific gene name and the specific accession number. Keep in mind that you can include more than two genes in one analysis run. Also, some commands are long and will wrap to a second line in this guide. Unless specified, assume that anything below “powershell” is meant to be inputted as one strand of code

Step 1: Activating the environment
Make a new terminal, and run these commands individually (each line is one code strand)
powershell
Set-ExecutionPolicy -Scope Process RemoteSigned,
.\\.venv\Scripts\Activate.ps1,
python -m pip install -r requirements.txt

Step 2: Find the accession
Search the gene on the NCBI database, and choose the human RefSeq mRNA (will start with NM_), and copy the accession with its version

Step 3: Make a gene list
In the terminal, enter this command
powershell
Set-Content my_genes.csv -Encoding ascii -Value "gene,accession","GENE_1,ACCESSION_1","GENE_2,ACCESSION_2" 

Step 4: Download the files.
Now you will need to download the gene files for your list. Use the command below
powershell
python src\download_seqs.py --email you@example.com --genes my_genes.csv --outdir data\raw\other


Step 5: Analyze the gene files
Now you will analyze the gene files you just downloaded. Use the command below to run the analyzation
powershell
python src\analyze_seqs.py data\raw\other\GENE_1.fasta data\raw\other\GENE_1.gb data\raw\other\GENE_2.fasta data\raw\other\GENE_2.gb --outdir outputs\new_genes 

Step 6: To make a GC% chart for your genes, input this command 
powershell
python src\plot_gc.py --summary outputs\new_genes\qc_summary.csv --out outputs\new_genes\gc_content.png 

Step 7: Checking results
Congrats! You just input some fresh genes into the program and got a graph too. Now, you will ensure that all the results came out well. If you see PASS within the terminal, it means the translation matches the NCBI’s description of the protein. FAIL means the record needs to be rechecked, most likely manually. NA means there was nothing to be compared (expected to happen to FASTA due to it lacking descriptions, an NA on GenBank can mean something went wrong). Make sure to check any additional results you have gotten from this program as well.

Additional features:
Protein Summary feature: Follow the guide until step 4 (minimum), so that the files are downloaded. Next, run this command.
powershell
python src\protein_summary.py data\raw\other\GENE_1.gb data\raw\other\GENE_2.gb --out outputs\new_genes\protein_summary.csv

This feature will use the GenBank files to analyze protein length, weight (kDa), and the isoelectric point (point where protein has no net charge). It will print a table, and save it as protein_summary.csv and protein_summary.md in outputs/new_genes. For one gene, delete the second file name

Some limitations of the code is that 
Sequences have to contain only A,T,C,G or N, and have to have at least 9 bases
One file failing validation will stop the whole analysis
Only the first annotated coding region is checked, and if unusual a record may result in a FAIL
Reading-frame translations use only the standard genetic code
Reusing gene names or output folders will overwrite earlier saves
Keep in mind this is a learning project, and not a clinical tool
