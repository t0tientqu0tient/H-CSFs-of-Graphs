from sage.all import *
from cysignals.alarm import alarm, AlarmInterrupt
# if augmentedbasis==True, returns coefficients in the m^n basis
# if augmentedbasis==False, returns coefficients in the m basis
# if printtotal==True, returns the total no. of homomorphisms (sum of all the coefficients in the m^n basis)
# timelimit is the number of seconds the code will run for before giving up
def Hcsf(G,H,augmentedbasis=True,printtotal=False,timelimit=1800):
    m=SymmetricFunctions(ZZ).m()
    VG=G.vertices()
    VH=H.vertices()
    n=len(VH)
    k=len(VG)
    CC=G.connected_components()
    VGseq=[CC[c][0] for c in range(len(CC))]
    Vprev=['']*len(CC)
    def type(f,R,S):
        preimages={y:[x for x in R if f[x]==y] for y in S}
        partition=[len(p) for p in preimages.values()]
        partition.sort(reverse=True)
        return partition
    def multinom(n,lam):
        r=[0]*sum(lam)
        for i in range(sum(lam)):
            r[i]=len([j for j in range(len(lam)) if lam[j]==i+1])
        return multinomial(r+[n-sum(r)])
    alarm(timelimit)
    try:
        for c in range(len(CC)):
            UnusedV=CC[c]
            v0=CC[c][0]
            UsedV=[v0]
            UnusedV.remove(CC[c][0])
            PrevV=[]
            while len(UnusedV)>0:
                Vsofar=[v for v in UsedV]
                MinNbd=[v for v in UnusedV if v in G.vertex_boundary(Vsofar)][0]
                p=[x for x in UsedV if G.has_edge(x,MinNbd)==True]
                UsedV.append(MinNbd)
                UnusedV.remove(MinNbd)
                PrevV.append(p[0])
            UsedV.remove(v0)
            Vprev+=PrevV
            VGseq+=UsedV
        XGH=0
        total=0
        T=[[] for i in range(k)]
        T[0]=[{VGseq[0]:u} for u in VH]
        while T!=[[] for i in range(k)]:
            j=max([i for i in range(k) if T[i]!=[]])
            if j==k-1:
                for f in T[j]:
                    XGH+=m(type(f,VG,VH))
                    total+=1
                T[j]=[]
            elif j<len(CC)-1:
                f=T[j][0]
                T[j].remove(f)
                T[j+1]+=[f|{VGseq[j+1]:u} for u in VH]
            else:
                f=T[j][0]
                T[j].remove(f)
                u=Vprev[j+1]
                NeiH=H.neighbors(f[u])
                v=VGseq[j+1]
                NeiG=[w for w in list(f.keys()) if G.has_edge(v,w)==True]
                NeiG.remove(u)
                for x in NeiH:
                    valid=True
                    for w in NeiG:
                        if H.has_edge(x,f[w])==False:
                            valid=False
                            break
                    if valid==True:
                        T[j+1]+=[f|{v:x}]
        if printtotal==True:
            print('total no. of homomorphisms =',total)
        if augmentedbasis==True:
            return m(XGH)
        else:
            XGHnonaug=0
            for lam in Partitions(k):
                XGHnonaug+=m(XGH).coefficient(lam)*m(lam)*factorial(n)/multinom(n,lam)
            return m(XGHnonaug)
    except AlarmInterrupt:
        return 'timeout'