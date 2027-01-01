from geom import *; import orb4, sys
def grow(k):
  # central tetrahedron with k attached
  t0=tets((0,0,0))[0]; S=list(t0)
  for p in t0[:k]:
    for x in [t for t in tets(p) if t!=t0][0]:
      if x not in S: S.append(x)
  return S
if __name__=='__main__':
  for k,nm in ((1,'g7'),(2,'g10'),(4,'g16')): orb4.work(grow(k),nm+'.pkl')
