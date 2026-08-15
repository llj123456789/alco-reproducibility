"""Integer optimization for the full-support (q=1) case."""
from math import ceil


def off_axis(r, u, v):
    vals = []
    for k in range(min(r, u) + 1):
        h = max(v + 1, r - k + 1)
        vals.append(u * (h - 1) - r + k * (k + 1) // 2 + (r-k)*(r-k+1)//2)
    return min(vals)


if __name__ == '__main__':
 bad=[]
 for a in range(0,16):
  for b in range(0,16):
   for c in range(0,16):
    if not a<=b<=c: continue
    target=ceil((a+b+c+2)**2/4)
    for u in range(1,11):
     for v in range(1,11):
      for w in range(1,11):
       lb=(max(c,u)+max(b,v)+max(a,w)+1+
           off_axis(a,u,v)+off_axis(b,u,w)+off_axis(c,v,w)+u*v*w-1)
       if lb<target:
        bad.append((target-lb,a,b,c,u,v,w,lb,target))
 print('bad',len(bad),'maxdef',max(x[0] for x in bad))
 for x in sorted(bad,key=lambda x:(x[1]+x[2]+x[3],x[1:7]))[:300]: print(x)
