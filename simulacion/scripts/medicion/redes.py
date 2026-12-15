"""Redes muestreadas: geometría no equivale a contacto DEM ni a fuerza."""
import math


def distancia_segmento(point, a, b):
    dx,dy=b[0]-a[0],b[1]-a[1]
    denom=dx*dx+dy*dy
    u=0. if denom == 0 else max(0.,min(1.,((point[0]-a[0])*dx+(point[1]-a[1])*dy)/denom))
    nearest=(a[0]+u*dx,a[1]+u*dy)
    return math.hypot(point[0]-nearest[0],point[1]-nearest[1]),nearest,u


def red_geometrica(positions, radii, factor=1.):
    if factor <= 0:
        raise ValueError('factor debe ser positivo')
    ids=sorted(positions)
    edges={}
    for i,ident in enumerate(ids):
        for other in ids[i+1:]:
            a,b=positions[ident],positions[other]
            distance=math.dist(a,b)
            if distance <= factor*(radii[ident]+radii[other]):
                edges[(ident,other)]={'distance_m':distance,
                    'overlap_m':max(0.,radii[ident]+radii[other]-distance),
                    'type':'geometric_proximity','force_N':None}
    return edges


def persistencia(previous,current):
    a,b=set(previous),set(current)
    return {'retention':len(a&b)/len(a) if a else None,
            'jaccard':len(a&b)/len(a|b) if a|b else None,
            'created':len(b-a),'destroyed':len(a-b)}


def componentes(nodes,edges):
    parent={i:i for i in nodes}
    def root(i):
        while parent[i] != i:
            i=parent[i]
        return i
    for a,b in edges:
        if a not in parent or b not in parent:
            raise ValueError('nodo de arista ausente')
        parent[root(a)]=root(b)
    groups={}
    for node in parent:
        groups.setdefault(root(node),set()).add(node)
    return list(groups.values())
