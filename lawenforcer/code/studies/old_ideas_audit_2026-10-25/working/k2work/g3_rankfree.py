"""G3 (Gate 584 T1-T2) brute check: K = n0 chi0 + n1 chi1 + n2 chi2 (Z3 characters).
Perfect neutral symmetric form <-> blocks (0,0),(1,2),(2,1) nondegenerate <-> n1 = n2 (n0 arbitrary).
Nonzero charge-s form exists <-> some block (i,j) with i+j=s mod 3 has n_i n_j > 0."""
sols=[]
for n0 in range(0,5):
    for n1 in range(0,5):
        for n2 in range(0,5):
            if n0+n1+n2==0: continue
            perfect_neutral = (n1==n2)
            def nonzero(s): return any(((i+j)%3==s) and [n0,n1,n2][i]*[n0,n1,n2][j]>0 for i in range(3) for j in range(3))
            if perfect_neutral and (nonzero(1) or nonzero(2)):
                sols.append((n0,n1,n2))
print('solutions (n0,n1,n2) up to 4:',sols[:12],'...')
print('min rank:',min(sum(s) for s in sols),' rank-2 solutions:',[s for s in sols if sum(s)==2])
print('all of form (a,b,b), b>0:',all(s[1]==s[2] and s[1]>0 for s in sols))
