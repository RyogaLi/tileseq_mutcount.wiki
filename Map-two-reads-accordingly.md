When I parse the sam files, I go through R1 and R2 at the same time so I can deal with one pair of the reads at the same time. 

One problem is that I need to align two reads accordingly to the reference (need to pile them up against the reference) so I can get the quality score from both reads. However right now my logic goes:

```python
for each read-pair in sam_r1 and sam_r2:
  filter out read-pairs that mapped perfectly (BOTH R1 and R2 have no mutations)
  filter out read-pairs that did not map to reference (EITHER one didn't map)
  check if read-pairs have the same ID (as I am reading the files line by line, they should have the same read ID, if not, means the read-pairs are not in pairs)
  
  get information and pass them to locate_mut.py
  call mutations in R1
  call mutations in R2

  For indel, take indels that occurred on both reads 
  For each pair of SNP: 
    Calculate posterior for snp from R1 and R2:


  
```