"""The atoms in the topology must stand in the order that the restraints count on."""
import re, sys
want = [6, 6, 8, 6, 6, 6, 1, 1, 1, 1, 1, 1, 1, 1]
text = open('../sys.parm7').read()
block = re.search(r'%FLAG ATOMIC_NUMBER\s+%FORMAT\(\S+\)\s+([\d\s-]+)', text).group(1).split()
have = [int(x) for x in block[:len(want)]]
if have != want:
    sys.exit('The order of the atoms in sys.parm7 is not the expected one:\n%s\n%s' % (have, want))
print('Atoms are in the expected order.')
