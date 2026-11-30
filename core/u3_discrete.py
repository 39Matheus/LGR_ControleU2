"""Ferramentas de sistemas de controle discretos; convenção u(k)=Kx(k)+r(k).

Referência: Sistemas de Controle (apostila DCA/UFRN), §§7.11-7.18.
A álgebra é exata sempre que dados racionais são utilizados. Em sistemas
obtidos por ZOH, a exponencial matricial também é mantida simbolicamente.
"""
from dataclasses import dataclass
import re
import sympy as sp

Z=sp.Symbol('z')
S=sp.Symbol('s')


def number(text):
    if isinstance(text,(sp.Number,int,float)):
        return sp.Rational(str(text)) if not isinstance(text,sp.Number) else text
    value=str(text).strip().replace('−','-').replace(',','.')
    if not re.fullmatch(r'[0-9+\-*/(). ]+',value):
        raise ValueError(f'Número inválido: {text!r}. Use decimais, inteiros ou frações.')
    result=sp.sympify(value, rational=True)
    if not result.is_number or result.is_real is not True:
        raise ValueError('Os elementos das matrizes devem ser números reais.')
    return result


def matrix(text):
    if isinstance(text,sp.MatrixBase): return sp.Matrix(text)
    if isinstance(text,(list,tuple)):
        m=sp.Matrix(text)
        return m.applyfunc(lambda v: sp.Rational(str(v)) if isinstance(v,sp.Float) else v)
    rows=[line.strip() for line in str(text).splitlines() if line.strip()]
    values=[[number(x) for x in row.split(';')] for row in rows]
    if not values or any(len(row)!=len(values[0]) for row in values):
        raise ValueError('Informe linhas com a mesma quantidade de entradas, separadas por ponto e vírgula.')
    return sp.Matrix(values)


def coefficients(text):
    if isinstance(text,(list,tuple)): return [number(x) for x in text]
    values=[x.strip() for x in str(text).split(';') if x.strip()]
    if not values: raise ValueError('Informe coeficientes separados por ;')
    return [number(x) for x in values]


def poles(text,expected=None):
    if isinstance(text,str):
        chunks=[x.strip() for x in text.split(';') if x.strip()]
    else:
        chunks=list(text)
    result=[]
    for chunk in chunks:
        if isinstance(chunk,str):
            term=chunk.replace('−','-').replace(',','.').replace('i','I').replace('j','I')
            if not re.fullmatch(r'[0-9I+\-*/(). ]+',term):
                raise ValueError(f'Polo inválido: {chunk}')
            term=re.sub(r'(\d|\))(?=I)',r'\1*',term)
            val=sp.nsimplify(sp.sympify(term,locals={'I':sp.I}),rational=True)
        else: val=sp.sympify(chunk)
        if not val.is_number or val.free_symbols: raise ValueError('Os polos devem ser numéricos.')
        result.append(val)
    if expected is not None and len(result)!=expected:
        raise ValueError(f'Informe exatamente {expected} polos, contando multiplicidades.')
    product=sp.expand(sp.prod(Z-p for p in result))
    if any(sp.simplify(sp.im(v))!=0 for v in sp.Poly(product,Z).all_coeffs()):
        raise ValueError('Os polos complexos devem aparecer em pares conjugados.')
    return tuple(result)


def state_matrices(G,H,C):
    G,H,C=matrix(G),matrix(H),matrix(C)
    if G.rows!=G.cols or G.rows<1: raise ValueError('A matriz dinâmica deve ser quadrada.')
    n=G.rows
    if H.shape!=(n,1): raise ValueError(f'A entrada deve ter dimensão {n}×1.')
    if C.shape!=(1,n): raise ValueError(f'A saída deve ter dimensão 1×{n}.')
    if any(v.free_symbols for M in (G,H,C) for v in M): raise ValueError('Somente entradas numéricas.')
    return G,H,C


def poly_matrix(poly,G,variable=Z):
    pp=sp.Poly(poly,variable)
    return sp.simplify(sum((pp.nth(i)*G**i for i in range(pp.degree()+1)),sp.zeros(G.rows)))


def poly_from_poles(target,n):
    target=poles(target,n)
    return sp.expand(sp.prod(Z-t for t in target))


def rank_data(G,H,C):
    G,H,C=state_matrices(G,H,C)
    n=G.rows
    W=sp.Matrix.hstack(*(G**i*H for i in range(n)))
    O=sp.Matrix.vstack(*(C*G**i for i in range(n)))
    return W,O


def numeric_eigs(G):
    return tuple(complex(v) for v in sp.nroots(G.charpoly(Z).as_expr(),maxsteps=100))


@dataclass(frozen=True)
class DiscreteAnalysis:
    G:sp.Matrix
    H:sp.Matrix
    C:sp.Matrix
    W:sp.Matrix
    O:sp.Matrix
    characteristic:sp.Expr
    eigenvalues:tuple
    stable:bool
    controllable:bool
    observable:bool


def analyze(G,H,C):
    G,H,C=state_matrices(G,H,C)
    W,O=rank_data(G,H,C)
    ev=numeric_eigs(G)
    return DiscreteAnalysis(G,H,C,W,O,sp.expand(G.charpoly(Z).as_expr()),ev,
                            all(abs(t)<1-1e-8 for t in ev),W.rank()==G.rows,O.rank()==G.rows)


@dataclass(frozen=True)
class DiscretePlacement:
    kind:str
    target:sp.Expr
    qG:sp.Matrix
    base:sp.Matrix
    inverse:sp.Matrix
    selector:sp.Matrix
    gain:sp.Matrix
    closed:sp.Matrix
    actual:sp.Expr
    eigenvalues:tuple


def allocate(G,H,C,target,kind='K'):
    a=analyze(G,H,C)
    n=a.G.rows
    if kind not in ('K','L'):raise ValueError('Tipo deve ser K ou L.')
    base=a.W if kind=='K' else a.O
    if base.rank()!=n:
        prop='controlável' if kind=='K' else 'observável'
        raise ValueError(f'O sistema não é {prop}: posto={base.rank()} < {n}; alocação arbitrária indisponível.')
    target=poly_from_poles(target,n)
    qG=poly_matrix(target,a.G)
    inv=base.inv()
    e=sp.zeros(n,1);e[-1]=1
    if kind=='K':
        selector=sp.simplify(e.T*inv)
        gain=sp.simplify(-selector*qG)
        closed=a.G+a.H*gain
    else:
        selector=sp.simplify(inv*e)
        gain=sp.simplify(qG*selector)
        closed=a.G-gain*a.C
    actual=sp.expand(closed.charpoly(Z).as_expr())
    if sp.simplify(target-actual)!=0:
        raise ArithmeticError('Conferência de polos falhou; confira as entradas.')
    return DiscretePlacement(kind,target,qG,base,inv,selector,gain,closed,actual,numeric_eigs(closed))


@dataclass(frozen=True)
class ZOH:
    A:sp.Matrix
    B:sp.Matrix
    C:sp.Matrix
    T:sp.Expr
    G:sp.Matrix
    H:sp.Matrix


def zoh(A,B,C,T=1):
    A,B,C=state_matrices(A,B,C)
    T=number(T)
    if T<=0:raise ValueError('O período T deve ser positivo.')
    n=A.rows
    augmented=sp.zeros(n+1)
    augmented[:n,:n]=A
    augmented[:n,n]=B
    E=(augmented*T).exp().applyfunc(sp.simplify)
    G=E[:n,:n]
    H=E[:n,n:n+1]
    return ZOH(A,B,C,T,G,H)


@dataclass(frozen=True)
class Canonical:
    A:sp.Matrix
    B:sp.Matrix
    C:sp.Matrix
    D:sp.Expr
    numerator:sp.Expr
    denominator:sp.Expr
    transfer:sp.Expr
    realization:str


def canonical(num,den,form='controlável'):
    numer=coefficients(num);denom=coefficients(den)
    if not denom or denom[0]==0:raise ValueError('Denominador inválido.')
    N=sp.Poly.from_list(numer,S); D=sp.Poly.from_list(denom,S)
    n=D.degree()
    if n<1 or N.degree()>n: raise ValueError('Função de transferência deve ser própria e de ordem positiva.')
    top=sp.Poly(N.as_expr()/D.LC(),S);bot=sp.Poly(D.as_expr()/D.LC(),S)
    direct,proper=sp.div(top,bot);D0=direct.as_expr()
    A=sp.zeros(n)
    for i in range(n-1):A[i,i+1]=1
    for j in range(n):A[n-1,j]=-bot.nth(j)
    B=sp.zeros(n,1);B[-1,0]=1
    C=sp.Matrix([[proper.nth(k) for k in range(n)]])
    if form=='observável': A,B,C=A.T,C.T,B.T
    elif form!='controlável':raise ValueError('Use controlável ou observável.')
    result=sp.factor((C*(S*sp.eye(n)-A).inv()*B)[0]+D0)
    original=sp.factor(N.as_expr()/D.as_expr())
    if sp.simplify(result-original)!=0:raise ArithmeticError('Realização canônica não reproduz a FT.')
    return Canonical(A,B,C,D0,top.as_expr(),bot.as_expr(),original,form)


@dataclass(frozen=True)
class DiscreteServo:
    G:sp.Matrix
    H:sp.Matrix
    C:sp.Matrix
    Ghat:sp.Matrix
    Hhat:sp.Matrix
    W:sp.Matrix
    desired:sp.Expr
    qGhat:sp.Matrix
    inverse:sp.Matrix
    Khat:sp.Matrix
    transform:sp.Matrix
    k2:sp.Matrix
    k1:sp.Expr
    closed:sp.Matrix
    actual:sp.Expr
    dc_gain:sp.Expr
    eigenvalues:tuple


def servo(G,H,C,target):
    """Seguidor discreto, §7.18, equações 7.44–7.48.

    A conversão dos ganhos usa [k2 k1]=[Khat+[0...01]] [G-I H; CG CH]^-1.
    """
    G,H,C=state_matrices(G,H,C)
    n=G.rows
    target=poly_from_poles(target,n+1)
    Ghat=sp.zeros(n+1)
    Ghat[:n,:n]=G
    Ghat[:n,n:n+1]=H
    Hhat=sp.zeros(n+1,1);Hhat[-1]=1
    W=sp.Matrix.hstack(*(Ghat**i*Hhat for i in range(n+1)))
    if W.rank()!=n+1:
        raise ValueError(f'Não é possível projetar seguidor: posto(Wc)={W.rank()} < {n+1}.')
    qGhat=poly_matrix(target,Ghat)
    e=sp.zeros(1,n+1);e[-1]=1
    inverse=W.inv()
    Khat=sp.simplify(e*inverse*qGhat)
    transform=sp.zeros(n+1)
    transform[:n,:n]=G-sp.eye(n)
    transform[:n,n:n+1]=H
    transform[n:n+1,:n]=C*G
    transform[n,n]=(C*H)[0]
    if transform.det()==0:
        raise ValueError('Transformação do seguidor singular; confira as matrizes.')
    gains=sp.simplify((Khat+e)*transform.inv())
    k2=gains[:,:n];k1=sp.simplify(gains[0,n])
    closed=sp.zeros(n+1)
    closed[:n,:n]=G
    closed[:n,n:n+1]=H
    closed[n:n+1,:n]=sp.simplify(k2-k2*G-k1*C*G)
    closed[n,n]=sp.simplify(1-(k2*H)[0]-k1*(C*H)[0])
    actual=sp.expand(closed.charpoly(Z).as_expr())
    if sp.simplify(actual-target)!=0:
        raise ArithmeticError('Polos da matriz aumentada diferem dos solicitados.')
    ref=sp.zeros(n+1,1);ref[-1]=k1
    xeq=(sp.eye(n+1)-closed).inv()*ref if (sp.eye(n+1)-closed).det()!=0 else None
    dc_gain=sp.simplify((C.row_join(sp.zeros(1,1))*xeq)[0]) if xeq is not None else sp.nan
    if dc_gain.is_number and abs(complex(sp.N(dc_gain))-1)>1e-7:
        raise ArithmeticError('Seguidor não apresentou ganho estacionário unitário.')
    return DiscreteServo(G,H,C,Ghat,Hhat,W,target,qGhat,inverse,Khat,transform,k2,k1,closed,actual,dc_gain,numeric_eigs(closed))