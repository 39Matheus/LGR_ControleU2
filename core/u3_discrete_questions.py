"""Listas U3L3 e U3L4: questões completas e operações independentes.

As etapas são compartilhadas entre Streamlit e os relatórios. A dinâmica
continua u=Kx (realimentação), G-LC (observador), §7.18 para servo discreto.
"""
from dataclasses import dataclass
import sympy as sp

from .u3_discrete import (Z, S, analyze, allocate, canonical, coefficients,
                          matrix, number, poles, servo, zoh, poly_matrix)


@dataclass(frozen=True)
class Step:
    kind:str
    value:str


@dataclass(frozen=True)
class Section:
    title:str
    steps:tuple
    chart:tuple=()     # poles reais/imaginários ou saída de simulação são construídos por UI/relatório


@dataclass(frozen=True)
class Document:
    title:str
    sections:tuple
    number:int
    list_label:str


def h(v):return Step('heading',str(v))
def m(v):return Step('math',str(v))
def p(v):return Step('note',str(v))
def ok(v):return Step('success',str(v))
def warning(v):return Step('warning',str(v))
def detail(v):return Step('detail_math',str(v))
def s(title,parts,chart=()):return Section(title,tuple(parts),tuple(chart))

def tex(expr,approximate=True):
    """Matrizes pequenas: resultado exacto se simples, numérico se extenso."""
    if isinstance(expr,sp.MatrixBase):
        if approximate:
            long=any(len(str(v))>11 for v in expr)
            if long: return sp.latex(expr.evalf(6))
        return sp.latex(expr)
    if isinstance(expr,sp.Basic):
        if approximate and len(str(expr))>95: return sp.latex(sp.N(expr,7))
        return sp.latex(expr)
    return sp.latex(expr)

def e(label,value,approximate=True):return m(f'{label}={tex(value,approximate)}')

def eq_poly(expr,variable=Z):return sp.latex(sp.expand(expr))


def system_steps(G,H,C,symbol='G'):
    return [h('Dados interpretados (conferência única)'),
            m(rf'{symbol}={tex(G)},\quad '+('H' if symbol=='G' else 'B')+rf'={tex(H)},\quad C={tex(C)}')]


def analysis_steps(G,H,C):
    a=analyze(G,H,C)
    zG=Z*sp.eye(a.G.rows)-a.G
    if a.G.rows==2:
        det_expand=f'({tex(zG[0,0])})({tex(zG[1,1])})-({tex(zG[0,1])})({tex(zG[1,0])})'
    else:det_expand=r'\det(zI-G)'
    seq=[h('1. Polinômio característico e estabilidade discreta'),
         m(r'\Delta(z)=\det(zI-G)='+rf'\det\left({tex(zG)}\right)'),
         m(r'\Delta(z)='+det_expand+'='+eq_poly(a.characteristic)),
         m(r'\lambda(G)\approx\left\{'+r',\;'.join(f'{v.real:.6g}{v.imag:+.6g}i' if abs(v.imag)>1e-10 else f'{v.real:.6g}' for v in a.eigenvalues)+r'\right\}'),
         m(r'\text{Condição discreta: }|\lambda_i|<1'),
         ok('Estável: todos os polos estão dentro do círculo unitário.') if a.stable else warning('Instável: existe polo com módulo maior ou igual a 1.'),
         h('2. Controlabilidade'),
         m(r'W_c=[H\quad GH\quad\ldots\quad G^{n-1}H]='+tex(a.W)),
         m(rf'\det(W_c)={tex(sp.factor(a.W.det()))},\quad \operatorname{{posto}}(W_c)={a.W.rank()}'),
         ok('Sistema controlável (posto completo).') if a.controllable else warning('Sistema não controlável.'),
         h('3. Observabilidade'),
         m(r'W_o=\begin{bmatrix}C\\CG\\\vdots\\CG^{n-1}\end{bmatrix}='+tex(a.O)),
         m(rf'\det(W_o)={tex(sp.factor(a.O.det()))},\quad \operatorname{{posto}}(W_o)={a.O.rank()}'),
         ok('Sistema observável (posto completo).') if a.observable else warning('Sistema não observável.')]
    if a.G.rows==2:
        seq.insert(seq.index(h('2. Controlabilidade'))+1,m(r'GH='+tex(a.G*a.H)))
        seq.insert(seq.index(h('3. Observabilidade'))+1,m(r'CG='+tex(a.C*a.G)))
    return seq


def placement_steps(result,kind='K',index=1):
    G=result.closed
    t='realimentação de estados' if kind=='K' else 'observador de estados'
    label='W_c' if kind=='K' else 'W_o'
    n=result.base.rows
    selector=r'e_n^T W_c^{-1}' if kind=='K' else r'W_o^{-1} e_n'
    formula=r'K=-e_n^TW_c^{-1}q(G)' if kind=='K' else r'L=q(G)W_o^{-1}e_n'
    closed_label=r'G+HK' if kind=='K' else r'G-LC'
    output=[h(f'{index}. Condição de existência — {t}'),
            m(rf'{label}={tex(result.base)},\quad \operatorname{{posto}}({label})={n}=n'),
            h(f'{index+1}. Polos e polinômio desejados'),
            m(r'\Delta_d(z)='+tex(sp.factor(result.target))+'='+eq_poly(result.target)),
            h(f'{index+2}. Calcular o polinômio matricial'),
            m('q(G)='+tex(result.target.subs(Z,sp.Symbol('G')))),
            e('q(G)',result.qG),
            h(f'{index+3}. Fórmula de Ackermann'),m(formula),
            detail(rf'{label}^{{-1}}={tex(result.inverse)}'),
            e(selector,result.selector),e(kind,result.gain),
            h(f'{index+4}. Conferência'),e(closed_label,result.closed),
            m(r'\det(zI-G_{\rm final})='+eq_poly(result.actual)+r'=\Delta_d(z)'),
            ok('Polos desejados conferidos exatamente; a convenção é u=Kx.' if kind=='K' else 'Polos do observador conferidos; o erro evolui com G-LC.')]
    return output


def canonical_steps(c):
    D=sp.Poly(c.denominator,S);N=sp.Poly(c.numerator,S)
    return [h('1. Normalização da função de transferência'),
            m(r'G(s)=\frac{'+tex(N.as_expr())+'}{'+tex(D.as_expr())+'}'),
            m(r'\alpha=['+r',\;'.join(tex(D.nth(i)) for i in range(D.degree()-1,-1,-1))+r']'),
            m(r'\beta=['+r',\;'.join(tex(N.nth(i)) for i in range(D.degree()-1,-1,-1))+r']'),
            h('2. Montagem da forma canônica '+c.realization),
            m(r'A='+tex(c.A)+r',\quad B='+tex(c.B)+r',\quad C='+tex(c.C)),
            e('D',c.D),
            h('3. Verificação da realização'),
            m(r'C(sI-A)^{-1}B+D='+tex(c.transfer)),
            ok('A função de transferência foi reconstruída exatamente.')]


def zoh_steps(result):
    return [h('1. Discretização exata com retenção de ordem zero'),
            m(r'G(T)=e^{AT},\qquad H(T)=\int_0^T e^{A\tau}B\,d\tau'),
            m(r'T='+tex(result.T)+r'\;\mathrm{s}'),
            h('2. Matrizes discretas obtidas'),
            e('G',result.G),e('H',result.H),
            detail(r'G\approx'+tex(result.G.evalf(5))+r',\quad H\approx'+tex(result.H.evalf(5))),
            ok('A discretização ZOH usa a exponencial em bloco; funciona mesmo se A for singular.')]


def servo_steps(r):
    n=r.G.rows
    return [h('1. Matriz aumentada conforme a apostila, §7.18'),
            p('Reunir a planta G,H em um sistema aumentado de ordem n+1; a última linha de Ĝ é nula.'),
            e(r'\widehat G',r.Ghat),e(r'\widehat H',r.Hhat),
            h('2. Controlabilidade do sistema aumentado'),
            m(r'W_c=[\widehat H\ \widehat G\widehat H\ \dots\ \widehat G^n\widehat H]'),
            e('W_c',r.W),m(rf'\operatorname{{posto}}(W_c)={r.W.rank()}=n+1={n+1}'),
            h('3. Polinômio dos polos pedidos'),m(r'\Delta_d(z)='+tex(sp.factor(r.desired))+'='+eq_poly(r.desired)),
            h('4. Ackermann para o sistema aumentado'),
            m(r'\widehat K=e_{n+1}^T W_c^{-1}q_d(\widehat G)'),
            e(r'q_d(\widehat G)',r.qGhat),
            detail(r'W_c^{-1}='+tex(r.inverse)),
            e(r'\widehat K',r.Khat),
            h('5. Recuperação de k_2 e k_1 — equação (7.48)'),
            m(r'[k_2\;k_1]=(\widehat K+e_{n+1}^T)M^{-1}'),p('com M = [G-I, H; CG, CH] no formato por blocos'),
            e(r'\begin{bmatrix}G-I&H\\CG&CH\end{bmatrix}',r.transform),
            e('k_2',r.k2),e('k_1',r.k1),
            m(r'u(k)=-k_2x(k)+k_1v(k),\quad v(k)=v(k-1)+r(k)-y(k)'),
            h('6. Conferência dos polos e seguimento de degrau'),
            e(r'G_{\rm malha}',r.closed),m(r'\det(zI-G_{\rm malha})='+eq_poly(r.actual)+r'=\Delta_d(z)'),
            e(r'\lim_{k\to\infty}y(k)/r(k)',r.dc_gain),
            ok('Todos os polos pedidos foram reproduzidos e o ganho estacionário de degrau é 1.')]


L3_PRESETS={
 1:{'kind':'discrete','G':[['1','0.1'],['0.5','0.1']],'H':[['1'],['0.1']],'C':[['1','1']]},
 2:{'kind':'discrete','G':[['0.0877','0.1786','-0.0691'],['-0.0595','0.0877','-0.1056'],['0','0','0.3679']],
    'H':[['-0.0561'],['-0.1438'],['0.9482']],'C':[['1','0','0']],
    'K':'-0.5+0.5i;-0.5-0.5i;0.5','L':'0.9+0.1i;0.9-0.1i;0.1'},
 3:{'kind':'continuous','A':[['0','1'],['0','0']],'B':[['0'],['1']],'C':[['1','1']],
    'T':'1','K':'0.25+0.5i;0.25-0.5i','L':'-0.5;0.5'},
}
L4_PRESETS={
 1:{'kind':'transfer','num':['3','-2'],'den':['1','1','0'],'T':'1',
    'servo':'0.5+0.2i;0.5-0.2i;-0.1'},
 2:{'kind':'discrete','G':[['1','0','2'],['0','1','0'],['2','3','-1']],
    'H':[['-1'],['0'],['0']],'C':[['1','0','1']],
    'servo':'0.5+0.5i;0.5-0.5i;-0.5+0.5i;-0.5-0.5i'},
}
TITLES={
 'U3L3':{1:'Questão 1 — polos, estabilidade, controlabilidade e observabilidade',
         2:'Questão 2 — realimentação e observador discretos',
         3:'Questão 3 — discretização, realimentação e observador'},
 'U3L4':{1:'Questão 1 — canônica, ZOH e seguidor discreto',
         2:'Questão 2 — possibilidade de seguidor de referência discreto'},
}


def solve_question(label,number):
    if label not in TITLES or number not in TITLES[label]:raise ValueError('Lista ou questão não reconhecida.')
    data=(L3_PRESETS if label=='U3L3' else L4_PRESETS)[number]
    sections=[]
    if data['kind']=='discrete':
        G,H,C=[matrix(data[k]) for k in ('G','H','C')]
        sections.append(s('Dados do sistema discreto',system_steps(G,H,C)))
    elif data['kind']=='continuous':
        A,B,C=[matrix(data[k]) for k in ('A','B','C')]
        sections.append(s('a) Discretização da planta',system_steps(A,B,C,'A')+zoh_steps(zoh(A,B,C,data['T']))))
        d=zoh(A,B,C,data['T']);G,H,C=d.G,d.H,d.C
    else:
        f=canonical(data['num'],data['den'])
        sections.append(s('a) Forma canônica controlável',canonical_steps(f)))
        d=zoh(f.A,f.B,f.C,data['T']);G,H,C=d.G,d.H,d.C
        sections.append(s('b) Discretização da planta, T=1 s',zoh_steps(d)))
    if label=='U3L3' and number==1:
        sections.append(s('Itens a), b) e c) — análise de estados',analysis_steps(G,H,C),analyze(G,H,C).eigenvalues))
    elif label=='U3L3' and number in (2,3):
        if number==3 and len(sections)==1: pass
        sections.append(s(('a)' if number==2 else 'b)')+' Realimentação de estados discreta',
            placement_steps(allocate(G,H,C,poles(data['K'],G.rows),'K'),'K'),
            allocate(G,H,C,poles(data['K'],G.rows),'K').eigenvalues))
        sections.append(s(('b)' if number==2 else 'c)')+' Observador discreto',
            placement_steps(allocate(G,H,C,poles(data['L'],G.rows),'L'),'L'),
            allocate(G,H,C,poles(data['L'],G.rows),'L').eigenvalues))
    else:
        label_section='c) Seguidor de degrau discreto' if number==1 else 'Projeto de seguidor: verificação de possibilidade'
        try:
            designed=servo(G,H,C,poles(data['servo'],G.rows+1))
            sections.append(s(label_section,servo_steps(designed),designed.eigenvalues))
        except ValueError as exc:
            # Quando impossível, explicar a limitação matemática em vez de atribuir ganhos arbitrários.
            n=G.rows
            Ghat=sp.zeros(n+1);Ghat[:n,:n]=G;Ghat[:n,n:n+1]=H
            Hhat=sp.zeros(n+1,1);Hhat[-1]=1
            W=sp.Matrix.hstack(*(Ghat**i*Hhat for i in range(n+1)))
            sections.append(s(label_section,[h('1. Formar o sistema aumentado'),
                  e(r'\widehat G',Ghat),e(r'\widehat H',Hhat),
                  h('2. Testar a controlabilidade de ordem '+str(n+1)),
                  m(r'W_c=[\widehat H\;\widehat G\widehat H\;\cdots\;\widehat G^n\widehat H]'),
                  e('W_c',W),m(rf'\operatorname{{posto}}(W_c)={W.rank()}<{n+1}'),
                  warning('Projeto impossível para os polos solicitados: o sistema aumentado não é controlável.'),
                  p('Conclusão fundamentada no posto, conforme a condição “se for possível” do enunciado.'),
                  detail(str(exc))]))
    return Document(TITLES[label][number],tuple(sections),number,label)


def custom_document(title,sections,label='U3L3'):
    return Document(title,tuple(sections),0,label)