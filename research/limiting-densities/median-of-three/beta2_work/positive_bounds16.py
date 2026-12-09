import positive_bound as p
import pickle
values=p.bounds(last=16)
pickle.dump([(z.mid().man_exp(),z.rad().man_exp()) for z in values],open('positive_bounds16.pickle','wb'))
assert values[9*64]<p.A('45.140')
assert values[14*64]<p.A('555.763')
assert values[64]<p.A('.07324')
assert values[64].exp()<p.A('1.2')
print('PASS positive comparison bounds needed for the right transform disks')
