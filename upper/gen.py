# random real point sets around p with their charge, computed from the definitions only (exact integers and fractions); used to test split.cpp
import random, sys
from fractions import Fraction as Fr
def det(a,b,c): return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
def cross(a,b,c,d):   # do the open segments ab and cd cross
    return det(a,b,c)*det(a,b,d)<0 and det(c,d,a)*det(c,d,b)<0
def ntri(Q,memo={}):   # triangulations of a simple polygon (counterclockwise), by definition: diagonals must lie inside
    n=len(Q); key=tuple(Q)
    if key in memo: return memo[key]
    def inside(i,j):   # is Q[i]Q[j] an inner diagonal
        for k in range(n):
            l=(k+1)%n
            if len({i,j,k,l})==4 and cross(Q[i],Q[j],Q[k],Q[l]): return False
        a,b,c=Q[i-1],Q[i],Q[(i+1)%n]
        if det(a,b,c)>0: return det(b,Q[j],a)>0 and det(Q[j],b,c)>0
        return not (det(b,Q[j],c)>=0 and det(Q[j],b,a)>=0)
    dg=[[abs(i-j) in (1,n-1) or (i!=j and inside(i,j)) for j in range(n)] for i in range(n)]
    c=[[0]*n for _ in range(n)]
    for i in range(n-1): c[i][i+1]=1
    for l in range(2,n):
        for i in range(n-l):
            j=i+l
            if dg[i][j]: c[i][j]=sum(c[i][k]*c[k][j] for k in range(i+1,j) if dg[i][k] and dg[k][j] and det(Q[i],Q[k],Q[j])>0)
    memo[key]=c[0][n-1]; return memo[key]
def weight(p,Q,b,L):   # 1 + b(6-d) + L(own - other), angles by definition
    n=len(Q); own=oth=0
    for i in range(n):
        a,q,c=Q[i-1],Q[i],Q[(i+1)%n]
        if n==3 or det(p,a,c)<0: own+=1
        elif det(a,q,c)<0: oth+=1
    return 1+b*(6-n)+L*(own-oth)
def charge(p,R,fl,b,L):   # fl: list of (parent flip or -1, side, point); sum over all subtrees with the root triangle
    n=len(fl); kids={}
    for f,(q,s,_) in enumerate(fl): kids[(q,s)]=f
    def poly(S):
        out=[]
        def edge(q,s,u,v):   # points strictly between u and v
            f=kids.get((q,s))
            if f is None or not S>>f&1: return
            w=fl[f][2]; edge(f,0,u,w); out.append(w); edge(f,1,w,v)
        for s in range(3): out.append(R[s]); edge(-1,s,R[s],R[(s+1)%3])
        return out
    tot=Fr(0)
    for S in range(1<<n):
        if all(not S>>f&1 or fl[f][0]<0 or S>>fl[f][0]&1 for f in range(n)):
            Q=poly(S); tot+=weight(p,Q,b,L)/ntri(Q)
    return tot
def wedge(p,u,v,w): return det(p,u,w)>0 and det(p,v,w)<0 and det(u,v,w)<0
def rnd(M=1000): return (random.randint(-M,M),random.randint(-M,M))
def valid(p,R,fl):
    if not all(det(p,R[s],R[(s+1)%3])>0 for s in range(3)) or det(*R)<=0: return False
    for q,s,w in fl:
        if q<0: u,v=R[s],R[(s+1)%3]
        else:
            uu=ends(R,fl,q); u,v=(uu[0],fl[q][2]) if s==0 else (fl[q][2],uu[1])
        if not wedge(p,u,v,w): return False
    P=[p]+list(R)+[f[2] for f in fl]
    return all(det(P[i],P[j],P[k])!=0 for i in range(len(P)) for j in range(i) for k in range(j))
def ends(R,fl,f):
    q,s,_=fl[f]
    if q<0: return R[s],R[(s+1)%3]
    a=ends(R,fl,q); return (a[0],fl[q][2]) if s==0 else (fl[q][2],a[1])
def new(nf):
    while True:
        p=(0,0); R=[rnd(300) for _ in range(3)]
        if not valid(p,R,[]): continue
        fl=[]; t=0
        while len(fl)<nf and t<4000:
            t+=1; q=random.randint(-1,len(fl)-1); s=random.randint(0,2 if q<0 else 1)
            if any(f[0]==q and f[1]==s for f in fl): continue
            lev=1; a=q
            while a>=0: lev+=1; a=fl[a][0]
            if lev>4: continue
            g=fl+[(q,s,rnd())]
            if valid(p,R,g): fl=g
        if len(fl)==nf: return p,R,fl
def order(R,fl):   # rotate so that the missing first flips are last; then level by level
    has=[any(f[0]==-1 and f[1]==s for f in fl) for s in range(3)]; na=sum(has)
    r=next(r for r in range(3) if all(has[(r+k)%3] for k in range(na)))
    R2=[R[(r+k)%3] for k in range(3)]; new=[]; mp={}; lev=[(-1,k) for k in range(3)]
    while lev:
        nx=[]
        for q,s in lev:
            oq,os=(-1,(r+s)%3) if q<0 else (mp[q],s)
            for f,(a,b,w) in enumerate(fl):
                if a==oq and b==os: mp[len(new)]=f; new.append((q,s,w)); nx+=[(len(new)-1,0),(len(new)-1,1)]
        lev=nx
    return R2,new
if __name__=="__main__":
    random.seed(int(sys.argv[1])); cnt=int(sys.argv[2]); steps=int(sys.argv[3]); b=Fr(sys.argv[4]); L=Fr(sys.argv[5])
    for _ in range(cnt):
        p,R,fl=new(random.randint(1,9)); c=charge(p,R,fl,b,L)
        for _ in range(steps):   # climb: move, add or drop a point
            R1,f1=list(R),list(fl); k=random.randint(0,len(fl)+2); d=random.choice((5,40,300)); mv=lambda w:(w[0]+random.randint(-d,d),w[1]+random.randint(-d,d))
            if k<3: R1[k]=mv(R1[k])
            else: f1[k-3]=f1[k-3][:2]+(mv(f1[k-3][2]),)
            if valid(p,R1,f1):
                c1=charge(p,R1,f1,b,L)
                if c1>=c: R,fl,c=R1,f1,c1
        R2,f2=order(R,fl); assert charge(p,R2,f2,b,L)==c
        P=[p]+R2+[f[2] for f in f2]; sg="".join("1" if det(P[i],P[j],P[k])>0 else "0" for k in range(len(P)) for j in range(k) for i in range(j))
        print(len(f2)," ".join("%d %d"%f[:2] for f in f2),sg,"%.9f"%float(c),flush=True)
