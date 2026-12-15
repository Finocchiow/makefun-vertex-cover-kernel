import os,sys
sys.setrecursionlimit(10000)
f=sorted(os.listdir('/input'))[0]
a=list(map(int,open('/input/'+f,'rb').read().split()))
out=[];i=1
for _ in range(a[0] if a else 0):
    n,m=a[i],a[i+1];i+=2
    adj=[0]*n;forced=0
    for _ in range(m):
        u,v=a[i],a[i+1];i+=2
        if u==v:forced|=1<<u
        else:adj[u]|=1<<v;adj[v]|=1<<u
    total=forced.bit_count();seen=forced
    if forced:
        for u in range(n):adj[u]&=~forced

    for s in range(n):
        if seen>>s&1 or not adj[s]:
            seen|=1<<s;continue
        # connected component + bipartition attempt
        comp=[];color={s:0};stack=[s];seen|=1<<s;bip=True
        while stack:
            u=stack.pop();comp.append(u)
            nb=adj[u]
            while nb:
                lsb=nb&-nb;v=lsb.bit_length()-1;nb^=lsb
                if v not in color:
                    color[v]=color[u]^1;seen|=1<<v;stack.append(v)
                elif color[v]==color[u]:bip=False
        cn=len(comp)
        if bip:
            # Koenig: min vertex cover = max matching (Kuhn)
            match={}
            def aug(u,vis):
                nb=adj[u]
                while nb:
                    lsb=nb&-nb;v=lsb.bit_length()-1;nb^=lsb
                    if v in vis:continue
                    vis.add(v)
                    if v not in match or aug(match[v],vis):
                        match[v]=u;return True
                return False
            for u in comp:
                if color[u]==0:aug(u,set())
            total+=len(match);continue
        # non-bipartite: min cover = cn - max clique in complement (Tomita MCS)
        cmask=0
        for u in comp:cmask|=1<<u
        cadj={u:(cmask^adj[u])^(1<<u) for u in comp}
        order=sorted(comp,key=lambda u:-cadj[u].bit_count())
        # greedy clique lower bound
        best=[0];cand=cmask
        for u in order:
            if cand>>u&1:
                best[0]+=1;cand&=cadj[u]
        def color_sort(P):
            ordered=[];colors=[];p=P[:];c=0
            while p:
                c+=1;rest=[];forbid=0
                for v in p:
                    if forbid>>v&1:rest.append(v)
                    else:
                        ordered.append(v);colors.append(c);forbid|=cadj[v]
                p=rest
            return ordered,colors
        def expand(P,colors,depth):
            for idx in range(len(P)-1,-1,-1):
                if depth+colors[idx]<=best[0]:return
                v=P[idx];av=cadj[v]
                newP=[u for u in P[:idx] if av>>u&1]
                if newP:
                    np_,nc=color_sort(newP)
                    expand(np_,nc,depth+1)
                elif depth+1>best[0]:best[0]=depth+1
        P,colors=color_sort(order)
        expand(P,colors,0)
        total+=cn-best[0]
    out.append(str(total))
open('/output/'+f[:-2]+'out','w').write('\n'.join(out))
