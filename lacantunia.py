#!/usr/bin/env python
# coding: utf-8

# # Lacantunia mitocondrial phylogenetic matrix assembly 
# 
# This Jupyter notebook outputs the DNA matrices of encoding mitocondrial genes
# of Siluriformes. The first section of the notebook downloads the sequences from GenBank,
# the second aligns the matrices. After the first section, the newly sequenced _Lacantunia_
# genes were appended to each fasta file manually; that is not shown in this notebook.

# In[ ]:


from Bio import Entrez, SeqIO
import pandas as pd
import subprocess
import re
import os

from credentials import credentials 
# An api key from Genbank is required for donwload


# In[ ]:


def multi_query(accession_list):
	"""Converts a list of accession numbers into a valid GenBank query."""
	return " OR ".join([f"{x}[Accession]" for x in accession_list])


def query(query_text, email, api_key=None, database="nucleotide"):
	"""Conducts init query to GenBank and provides first result object."""
	Entrez.email = email  #"nrsalinas@gmail.com"
	if api_key:
		Entrez.api_key = api_key 
	handle = Entrez.esearch(db = database, term = query_text, usehistory = "y", idtype = "acc", retmax = 2000)
	res = Entrez.read(handle)
	handle.close()
	return res


def extract(seq_collection, accession, init_pos, end_pos):
	alpha = int(re.sub(r'[^\d]', '', init_pos)) - 1
	omega = int(re.sub(r'[^\d]', '', end_pos))
	return seq_collection[accession][alpha:omega]


def write_fasta(gene_file, taxon, sequence):
	th_fas = f'>{taxon}\n'

	for i in range(0, len(sequence) + 1, 80):
		th_fas += sequence[i:(i+80)] + '\n'

	with open(gene_file, 'a') as fh:
		fh.write(th_fas)


# In[ ]:


out_fol = 'matrices' # Matrices to align, only genes publicly available in GenBank
out_fol_complete = 'matrices_complete' # Matrices to align, all terminals
last = 'last_annotated' # Last gene sets annotated, genome in Genbank without annotations
alg_sub_fol = 'aligments_subset' # Only fully annontated data in Genebank
alg_fol = 'aligments' # Includes non annotated mitochondrial genomes submited by Arroyave lab
acc_file = 'Mitogenomas_Siluriformes.csv' # Genebank accession numbers
outgroup_file = 'outgroups_sampling.csv'
outfile_roots = ['atp6', 'atp8', 'cox1', 'cox2', 'cox3', 'cytb', 'nd1' ,'nd2' ,'nd3' ,'nd4', 'nd4l' ,'nd5', 'nd6']


# In[ ]:


# Remove previously downloaded files, clean directories

if os.path.exists(out_fol_complete):
	for d,s,f in os.walk(out_fol_complete):
		for file in f:
			os.remove(os.path.join(d, file))
	os.rmdir(out_fol_complete)

os.mkdir(out_fol_complete)

if os.path.exists(out_fol):
	for d,s,f in os.walk(out_fol):
		for file in f:
			os.remove(os.path.join(d, file))
	os.rmdir(out_fol)

os.mkdir(out_fol)

for root in outfile_roots:
	path = os.path.join(out_fol, f'{root}.fasta')
	with open(path, 'w') as fh:
		fh.write('')

if os.path.exists(alg_sub_fol):
	for d,s,f in os.walk(alg_sub_fol):
		for file in f:
			os.remove(os.path.join(d, file))
	os.rmdir(alg_sub_fol)

os.mkdir(alg_sub_fol)

if os.path.exists(alg_fol):
	for d,s,f in os.walk(alg_fol):
		for file in f:
			os.remove(os.path.join(d, file))
	os.rmdir(alg_fol)

os.mkdir(alg_fol)


# In[ ]:


# Prettify seq names in last annotated set

thnames = set()
for d,s,f in os.walk(last):
	for file in f:
		print(file)
		bffr = ""
		with open(os.path.join(d, file), 'r') as fhandle:
			for line in fhandle:
				if line.startswith('>'):
					bits = re.split("_", line.strip())
					if len(bits) > 2:
						#print(line.strip())
						new_name = f">{bits[1]}_{bits[2]}\n"
						bffr += new_name
					else:
						bffr += line
				else:
					bffr += line
		with open(os.path.join(d, file), 'w') as fhandle:
				fhandle.write(bffr)



# ## Download sequences from Genbank

# In[ ]:


tab = pd.read_csv(acc_file)
tab_og = pd.read_csv(outgroup_file)
accs = tab.Accession.tolist() + tab_og.Accession.tolist()
#print(len(accs))
q = multi_query(accs)
r = query(q, credentials["email"], credentials["api_key"], "nucleotide")

fetch_handle = Entrez.efetch(
	db = 'nucleotide',
	rettype = "gb",
	retmode = "text",
	retstart = 0,
	retmax = 200,
	webenv = r['WebEnv'],
	query_key = r['QueryKey'],
	idtype="acc",
)

t = fetch_handle.read()


# In[ ]:


# Loop over text downloaded from Genbank and extract target loci sequences

in_cds = False
in_seq = False
init = None
end = None
name = None
complement = None
seq = ""
seq_coll = {}
sp = None
acc = None
master = {} # sp -> gene -> location -> complement

for line in t.split("\n"):
	line = line.strip()

	if re.search("ACCESSION", line):
		acc = re.sub("ACCESSION", "", line)
		acc = acc.strip()
		in_cds = False
		in_seq = False
		init = None
		end = None
		name = None
		complement = None
		seq = ""
		sp = None
		product = None

	if re.search("ORGANISM", line):
		sp = re.sub("ORGANISM", "", line)
		sp = sp.strip()
		sp = re.sub(r"\s+", "_", sp).capitalize()

	if re.search(r"^CDS", line):
		in_cds = True
		"""
		if name:
			#print(sp, name, init, end, complement)
			if (sp, acc) in master:
				master[(sp, acc)][name] = (init, end, complement)
			else:
				master[(sp, acc)] = {name: (init, end, complement)}
		"""
		bits = re.split(r"\s+", line)
		tidbits = re.split(r"\.\.", bits[1])
		init = tidbits[0]
		end = tidbits[1]
		name = None
		complement = None

		if re.search(r"complement", line, flags=re.I):
			complement = True
			init = re.sub(r"[^\d]", "", init)
			end = re.sub(r"[^\d]", "", end)

		else:
			complement = False

	if re.search(r"^\/gene=", line) and in_cds:
		bits = re.split(r"=+", line)
		name = re.sub(r'"', '', bits[1]).lower()

	if re.search(r"^\/product=", line) and in_cds:
		bits = re.split(r"=+", line)
		product = re.sub(r'"', '', bits[1]).lower()

	if re.search(r"^\/translation=", line) and in_cds:
		in_cds = False
		if name is None:
			name = product
		if (sp, acc) in master:
			master[(sp, acc)][name] = (init, end, complement)
		else:
			master[(sp, acc)] = {name: (init, end, complement)}

	if re.search(r"ORIGIN", line):
		#print(sp, name, init, end, complement)
		"""
		if (sp, acc) in master:
			master[(sp, acc)][name] = (init, end, complement)
		else:
			master[(sp, acc)] = {name: (init, end, complement)}
		"""
		in_seq = True
		continue

	if in_seq:

		if re.search(r"\/\/", line):
			#print(seq)
			seq_coll[acc] = seq
			seq = ""
			in_seq = False
			continue

		else:
			seq += re.sub(r"[^a-z]", "", line)
			#bits = re.split(r"\s+", line)
			#seq += "".join(bits[1:])


# In[ ]:


# Check if some data is missing from the processing routine above

print("Terminals missing some genes:\n")

for sp in master:
	#print(sp)
	genes = master[sp]
	#print(genes)
	l = len(genes)
	#print(sorted([i for i in genes]))
	gene_names = []
	for g in sorted([i for i in genes]):
		if re.search(r'atp?[\w\s]*6', g, flags=re.I):
			gene_names.append('atp6')
		if re.search(r'atp?[\w\s]*8', g, flags=re.I):
			gene_names.append('atp8')
		if re.search(r'cox?(i|1)$', g, flags=re.I):
			gene_names.append('cox1')
		if re.search(r'cox?(ii|2)$', g, flags=re.I):
			gene_names.append('cox2')
		if re.search(r'cox?(iii|3)$', g, flags=re.I):
			gene_names.append('cox3')
		if re.search(r'cy?t?[\s\w]*b', g, flags=re.I):
			gene_names.append('cytb')
		if re.search(r'nd1$', g, flags=re.I):
			gene_names.append('nd1')
		if re.search(r'nd2$', g, flags=re.I):
			gene_names.append('nd2')
		if re.search(r'nd3$', g, flags=re.I):
			gene_names.append('nd3')
		if re.search(r'nd4$', g, flags=re.I):
			gene_names.append('nd4')
		if re.search(r'nd4l$', g, flags=re.I):
			gene_names.append('nd4l')
		if re.search(r'nd5$', g, flags=re.I):
			gene_names.append('nd5')
		if re.search(r'nd6$', g, flags=re.I):
			gene_names.append('nd6')

	if l < 13:
		print(sp, [i for i in outfile_roots if not i in gene_names])
	#print(l, ' '.join(gene_names), sp)


# In[ ]:


# Once all Genbank sequences are downloaded and preprocessed, write fasta files

for sp in master:
	#print(sp)
	genes = master[sp]
	#print(genes)
	l = len(genes)
	#print(sorted([i for i in genes]))
	gene_names = ""
	for g in sorted([i for i in genes]):

		if re.search(r'atp?[\w\s]*6', g, flags=re.I):
			path = os.path.join(out_fol, 'atp6.fasta')
			th_seq = extract(seq_coll, sp[1], genes[g][0], genes[g][1])
			write_fasta(path, sp[0], th_seq)

		if re.search(r'atp?[\w\s]*8', g, flags=re.I):
			path = os.path.join(out_fol, 'atp8.fasta')
			th_seq = extract(seq_coll, sp[1], genes[g][0], genes[g][1])
			write_fasta(path, sp[0], th_seq)

		if re.search(r'cox?(i|1)$', g, flags=re.I):
			path = os.path.join(out_fol, 'cox1.fasta')
			th_seq = extract(seq_coll, sp[1], genes[g][0], genes[g][1])
			write_fasta(path, sp[0], th_seq)

		if re.search(r'cox?(ii|2)$', g, flags=re.I):
			path = os.path.join(out_fol, 'cox2.fasta')
			th_seq = extract(seq_coll, sp[1], genes[g][0], genes[g][1])
			write_fasta(path, sp[0], th_seq)

		if re.search(r'cox?(iii|3)$', g, flags=re.I):
			path = os.path.join(out_fol, 'cox3.fasta')
			th_seq = extract(seq_coll, sp[1], genes[g][0], genes[g][1])
			write_fasta(path, sp[0], th_seq)

		if re.search(r'cy?t?[\s\w]*b', g, flags=re.I):
			path = os.path.join(out_fol, 'cytb.fasta')
			th_seq = extract(seq_coll, sp[1], genes[g][0], genes[g][1])
			write_fasta(path, sp[0], th_seq)

		if re.search(r'nd1$', g, flags=re.I):
			path = os.path.join(out_fol, 'nd1.fasta')
			th_seq = extract(seq_coll, sp[1], genes[g][0], genes[g][1])
			write_fasta(path, sp[0], th_seq)

		if re.search(r'nd2$', g, flags=re.I):
			path = os.path.join(out_fol, 'nd2.fasta')
			th_seq = extract(seq_coll, sp[1], genes[g][0], genes[g][1])
			write_fasta(path, sp[0], th_seq)

		if re.search(r'nd3$', g, flags=re.I):
			path = os.path.join(out_fol, 'nd3.fasta')
			th_seq = extract(seq_coll, sp[1], genes[g][0], genes[g][1])
			write_fasta(path, sp[0], th_seq)

		if re.search(r'nd4$', g, flags=re.I):
			path = os.path.join(out_fol, 'nd4.fasta')
			th_seq = extract(seq_coll, sp[1], genes[g][0], genes[g][1])
			write_fasta(path, sp[0], th_seq)

		if re.search(r'nd4l$', g, flags=re.I):
			path = os.path.join(out_fol, 'nd4l.fasta')
			th_seq = extract(seq_coll, sp[1], genes[g][0], genes[g][1])
			write_fasta(path, sp[0], th_seq)

		if re.search(r'nd5$', g, flags=re.I):
			path = os.path.join(out_fol, 'nd5.fasta')
			th_seq = extract(seq_coll, sp[1], genes[g][0], genes[g][1])
			write_fasta(path, sp[0], th_seq)

		if re.search(r'nd6$', g, flags=re.I):
			path = os.path.join(out_fol, 'nd6.fasta')
			th_seq = extract(seq_coll, sp[1], genes[g][0], genes[g][1])
			write_fasta(path, sp[0], th_seq)
#	print(l, gene_names, sp)


# ## Alignments
# 
# Code was written for Muscle and MAFTT, but only the latter was used in the final analyses. The former is included for reference.

# In[ ]:


# Muscle alignments of subset sequences (no genomes without public annotation)
# NOT USED

for d,s,f in os.walk(out_fol):
	for file in f:
		root = file.rstrip(".fasta")
		res = subprocess.run(
			["muscle", "-align", os.path.join(out_fol,file), "-output", os.path.join(alg_sub_fol, f"{root}_alg.fasta")],
			shell=False, 
			capture_output=True, 
			text=True)
		print(res.stdout)


# In[ ]:


# MAFFT alignments of complete set of sequences

for rut in ['atp6', 'atp8', 'cox1', 'cox2', 'cox3', 'cytb', 'nd1' ,'nd2' ,'nd3' ,'nd4', 'nd4l' ,'nd5', 'nd6']:#outfile_roots:
	bffr = ""
	print(rut)

	with open(os.path.join(last, f"{rut}.fasta"), 'r') as fh:
		for line in fh:
			bffr += line

	with open(os.path.join(out_fol, f"{rut}.fasta"), 'r') as fh:
		for line in fh:
			bffr += line

	with open(os.path.join(out_fol_complete, f"{rut}.fasta"), 'w') as fh:
		fh.write(bffr)

	res = subprocess.run(
			["mafft", "--globalpair", "--maxiterate", "1000", os.path.join(out_fol_complete, f"{rut}.fasta")],
			shell=False, 
			capture_output=True, 
			text=True)

	with open(os.path.join(alg_fol, f"{rut}_alg.fasta"), 'w') as fh:
		fh.write(res.stdout)

