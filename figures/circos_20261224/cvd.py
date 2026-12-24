"""Simula protanopia, deuteranopia e tritanopia (Machado et al. 2009, severidade 1) e mede a separação entre cores (OKLab x100)."""
import numpy as np, itertools
M={"normal":np.eye(3),"protan":np.array([[.152286,1.052583,-.204868],[.114503,.786281,.099216],[-.003882,-.048116,1.051998]]),
"deutan":np.array([[.367322,.860646,-.227968],[.280085,.672501,.047413],[-.011820,.042940,.968881]]),
"tritan":np.array([[1.255528,-.076749,-.178779],[-.078411,.930809,.147602],[.004733,.691367,.303900]])}
lin=lambda c:np.where(c<=.04045,c/12.92,((c+.055)/1.055)**2.4); enc=lambda c:np.where(c<=.0031308,c*12.92,1.055*np.clip(c,0,1)**(1/2.4)-.055)
def sim(rgb,k): return np.clip(lin(rgb)@M[k].T,0,1)
def lab(l):
    a=l@np.array([[.4122214708,.5363325363,.0514459929],[.2119034982,.6806995451,.1073969566],[.0883024619,.2817188376,.6299787005]]).T
    return np.cbrt(a)@np.array([[.2104542553,.7936177850,-.0040720468],[1.9779984951,-2.4285922050,.4505937099],[.0259040371,.7827717662,-.8086757660]]).T
h=lambda s:np.array([int(s[i:i+2],16) for i in(1,3,5)])/255
def table(p):
    for k in M:
        d=sorted((round(100*float(np.linalg.norm(lab(sim(h(p[a]),k))-lab(sim(h(p[b]),k)))),1),a,b) for a,b in itertools.combinations(p,2)); print(" ",k,d[:4])
if __name__=="__main__":
    print("paleta dos mapas atuais"); table(dict(I="#257de0",III="#f2a600",IV="#f47230",ATP="#00b894",rRNA="#6a4ce2",tRNA="#9a9a9a"))
    print("Okabe-Ito"); table(dict(I="#0072B2",III="#F0E442",IV="#D55E00",ATP="#009E73",rRNA="#CC79A7",tRNA="#9a9a9a"))
    print("Okabe-Ito, tRNA escuro"); table(dict(I="#0072B2",III="#F0E442",IV="#D55E00",ATP="#009E73",rRNA="#CC79A7",tRNA="#4d4d4d"))
    print("Okabe-Ito, ATP azul-claro"); table(dict(I="#0072B2",III="#F0E442",IV="#D55E00",ATP="#56B4E9",rRNA="#CC79A7",tRNA="#4d4d4d"))
