This pseudocode shows the logic of selecting variants with user-defined posterior threshold

```python

# we are given two lists of mutations (mutations found in read 1 and read 2)
# r1_mut = [['1063', 'C', 'A', '/'], ['1064', 'C', 'A', '/'], ['1077', 'C', 'A', '/']]
# r2_mut = [['1063', 'C', 'A', '/'], ['1064', 'C', 'A', '/'], ['1077', 'C', 'A', '/']]

# first merge these two and convert to a df
all_mut = r1_mut + r2_mut
mut_df = pd.DataFrame(all_mut, columns = ["pos", "ref", "alt", "qual"])


```