"""Integer optimization for the strengthened q=1 guaranteed core."""
from functools import lru_cache
from math import ceil
from q1_optimize import off_axis


@lru_cache(None)
def core_count(a, b, c):
    if min(a, b, c) < 0:
        return 0
    return sum(x+y <= a and x+z <= b and y+z <= c
               for x in range(min(a, b)+1)
               for y in range(min(a, c)+1)
               for z in range(min(b, c)+1))


@lru_cache(None)
def bounded_triangle(a,u,v):
    return sum(max(0,min(v,a-x)+1) for x in range(u+1))


@lru_cache(None)
def overlap_with_box(a, b, c, u, v, w):
    plane=(bounded_triangle(a,u,v)+bounded_triangle(b,u,w)+bounded_triangle(c,v,w)
           -(min(u,a,b)+1)-(min(v,a,c)+1)-(min(w,b,c)+1)+1)
    positive=0
    for x in range(1,u+1):
        for y in range(1,v+1):
            if x+y<=a:
                positive += max(0,min(w,b-x,c-y))
    # The corner f is absent from both the guaranteed positive core and box.
    positive -= int(u+v <= a and u+w <= b and v+w <= c)
    return plane+positive


@lru_cache(None)
def current_plane_offaxis(r, u, v):
    M=max(r,u,v)+1
    return sum((x+y <= r) or (x <= u and y <= v)
               for x in range(1,M+1) for y in range(1,M+1))


@lru_cache(None)
def core_union(a, b, c, u, v, w):
    tri = lambda n: (n+1)*(n+2)//2
    plane = (tri(a)+tri(b)+tri(c)-(min(a,b)+1)
             -(min(a,c)+1)-(min(b,c)+1)+1)
    # Translate the strictly positive core by (1,1,1).
    positive = core_count(a-2,b-2,c-2)
    killed = core_count(a-u-v, b-u-w, c-v-w)
    box = (u+1)*(v+1)*(w+1)-1
    union = plane+positive-killed+box-overlap_with_box(a,b,c,u,v,w)
    # The pair borders have distinct positive pure normal forms on the
    # complementary axis.  Add only the part not already in core union/box.
    union += max(0, c-max(a,b,u))
    union += max(0, b-max(a,c,v))
    union += max(0, a-max(b,c,w))
    # Exact Ferrers-plane minima beyond (triangle union box-face rectangle).
    union += max(0, off_axis(a,u,v)-current_plane_offaxis(a,u,v))
    union += max(0, off_axis(b,u,w)-current_plane_offaxis(b,u,w))
    union += max(0, off_axis(c,v,w)-current_plane_offaxis(c,v,w))
    return union


def main(limit_f=12, limit_count=40, aggregate_slack=5):
    bad = []
    for u in range(1, limit_f+1):
        for v in range(1, limit_f+1):
            for w in range(1, limit_f+1):
                maxs=min(3*limit_count, 3*(u+v+w),
                         u+v+w+aggregate_slack,u*v+u*w+v*w)
                for s in range(maxs+1):
                    for a in range(min(limit_count,s)+1):
                        for b in range(min(limit_count,s-a)+1):
                            c=s-a-b
                            if c>limit_count: continue
                            # Rigorous full-relation sector bound: comparing a
                            # pair-supported boundary relation with the unique
                            # full-support relation gives at most u+v+w
                            # members in each of the three support families.
                            if max(a,b,c) > u+v+w:
                                continue
                            if a > u*v+w-1 or b > u*w+v-1 or c > v*w+u-1:
                                continue
                            if s > u*v+u*w+v*w:
                                continue
                            if s > u+v+w+aggregate_slack:
                                continue
                            target = ceil((s+2)**2/4)
                            lb = core_union(a,b,c,u,v,w)
                            if lb < target:
                                bad.append((target-lb, a,b,c,u,v,w,lb,target))
    print('bad', len(bad), 'maxdef', max((x[0] for x in bad), default=0))
    from collections import Counter
    print('by-s', sorted(Counter(sum(x[1:4]) for x in bad).items()))
    print('by-def', sorted(Counter(x[0] for x in bad).items()))
    for row in sorted(bad, key=lambda x:(sum(x[1:4]),x[4:7],x[1:4]))[:50]:
        print(row)
    print('largest-s')
    for row in sorted(bad,key=lambda x:(sum(x[1:4]),x[4:7],x[1:4]))[-20:]:print(row)


if __name__ == '__main__':
    import sys
    main(*(map(int,sys.argv[1:])) if len(sys.argv)>1 else ())
