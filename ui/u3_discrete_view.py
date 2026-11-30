"""Unidade 3, Listas 3 e 4: interface padronizada à Unidade 2.

Operação única com inputs editáveis, presets por questão, visualização de dados,
resolução manual reproduzível, verificação gráfica, exportação PDF/HTML/ZIP.
"""
import math
import streamlit as st
import sympy as sp
import plotly.graph_objects as go

from core.u3_discrete import analyze, allocate, canonical, coefficients, matrix, poles, servo, zoh
from core.u3_discrete_questions import (
    L3_PRESETS, L4_PRESETS, TITLES, Step, s, system_steps, analysis_steps,
    canonical_steps, zoh_steps, placement_steps, servo_steps, custom_document, solve_question,
    e, h, m, warning,
)
from reports.u3_discrete_export import build_html, build_pdf, build_list_zip

LISTS={"U3L3":"Lista 3 — Controle discreto","U3L4":"Lista 4 — Seguidor discreto"}
OPERATIONS=[
    "Análise discreta — estabilidade, controlabilidade e observabilidade",
    "Discretização ZOH (G e H)",
    "Forma canônica controlável",
    "Forma canônica observável",
    "Realimentação discreta — K",
    "Observador discreto — L",
    "Seguidor de referência discreto — degrau",
]
REPRESENTATIONS=["Matrizes discretas G, H, C","Matrizes contínuas A, B, C","Função de transferência G(s)"]


@st.cache_data(show_spinner=False)
def _complete(label,number):
    return solve_question(label,number)


def _document_signature(document):
    """Chave baseada no conteúdo integral, não na identidade do objeto.

    Streamlit não sabe calcular o hash de certos objetos do SymPy usados
    nos gráficos. Cada alteração nas contas ou nos polos muda esta chave.
    """
    return (
        document.list_label,
        document.number,
        document.title,
        tuple(
            (
                section.title,
                tuple((step.kind, step.value) for step in section.steps),
                tuple(str(pole) for pole in section.chart),
            )
            for section in document.sections
        ),
    )


@st.cache_data(show_spinner=False)
def _cached_export(format_name, signature, _document):
    """Somente _document é ignorado: a chave textual contém todos os dados."""
    if format_name == "pdf":
        return build_pdf(_document)
    if format_name == "html":
        return build_html(_document)
    raise ValueError(f"Formato de exportação desconhecido: {format_name}")


def _pdf(document):
    return _cached_export("pdf", _document_signature(document), document)


def _html(document):
    return _cached_export("html", _document_signature(document), document)


@st.cache_data(show_spinner=False)
def _zip(label):
    return build_list_zip(label,solve_question,len(TITLES[label]))


def _plot(poles_values,key):
    vals=[complex(x) for x in poles_values]
    xx=[math.cos(2*math.pi*i/180) for i in range(181)]
    yy=[math.sin(2*math.pi*i/180) for i in range(181)]
    fig=go.Figure()
    fig.add_trace(go.Scatter(x=xx,y=yy,mode='lines',name='Círculo unitário',line=dict(color='#8094b5',dash='dash')))
    fig.add_trace(go.Scatter(x=[x.real for x in vals],y=[x.imag for x in vals],mode='markers+text',name='Polos',
        text=[f'{x.real:.3f}{x.imag:+.3f}i' if abs(x.imag)>1e-8 else f'{x.real:.3f}' for x in vals],
        textposition='top center',marker=dict(symbol='x',size=12,color='#245a91')))
    radius=max([1.2]+[abs(v.real)+.2 for v in vals]+[abs(v.imag)+.2 for v in vals]);
    fig.update_layout(template='plotly_white',height=375,margin=dict(l=20,r=20,t=15,b=20),
        xaxis=dict(title='Re(z)',range=[-radius,radius],zeroline=True),
        yaxis=dict(title='Im(z)',range=[-radius,radius],scaleanchor='x',scaleratio=1),
        legend=dict(orientation='h',y=-.22))
    st.plotly_chart(fig,use_container_width=True,key=key)


def _steps(steps):
    optional=[]
    for part in steps:
        if part.kind=='heading':st.markdown('#### '+part.value)
        elif part.kind=='math':st.latex(part.value)
        elif part.kind=='detail_math':optional.append(part.value)
        elif part.kind=='success':st.success(part.value)
        elif part.kind=='warning':st.warning(part.value)
        else:st.caption(part.value)
    if optional:
        with st.expander('Operações complementares (opcionais)'):
            for expression in optional:st.latex(expression)


def _sections(document,skip_data=False):
    for i,section in enumerate(document.sections):
        if skip_data and section.title in ("Dados contínuos","Dados discretos"):
            continue
        st.markdown('### '+section.title)
        _steps(section.steps)
        if section.chart:
            with st.expander('Verificação gráfica — polos no plano z',expanded=False):
                _plot(section.chart,f'u3x_chart_{document.list_label}_{document.number}_{i}')
        if i+1<len(document.sections):st.divider()


def _downloads(document,identifier):
    left,right=st.columns(2)
    with left:
        st.download_button('Baixar PDF completo',_pdf(document),file_name=f'{identifier}.pdf',
            mime='application/pdf',use_container_width=True,key=identifier+'_pdf')
    with right:
        st.download_button('Baixar HTML completo',_html(document),file_name=f'{identifier}.html',
            mime='text/html',use_container_width=True,key=identifier+'_html')


def _matrix_txt(data):
    return '\n'.join('; '.join(str(x) for x in row) for row in data)


def _preset_changed():
    preset=st.session_state['u3x_preset']
    index=st.session_state['u3x_list']
    data=(L3_PRESETS if index=='U3L3' else L4_PRESETS)[preset]
    if data['kind']=='discrete':
        st.session_state['u3x_rep']=REPRESENTATIONS[0]
        for k in ('G','H','C'):st.session_state['u3x_'+k]=_matrix_txt(data[k])
    elif data['kind']=='continuous':
        st.session_state['u3x_rep']=REPRESENTATIONS[1]
        for k in ('A','B','C'):st.session_state['u3x_'+k]=_matrix_txt(data[k])
    else:
        st.session_state['u3x_rep']=REPRESENTATIONS[2]
        st.session_state['u3x_num']='; '.join(data['num'])
        st.session_state['u3x_den']='; '.join(data['den'])
    st.session_state['u3x_T']=float(data.get('T',1))
    if data.get('servo'):
        st.session_state['u3x_operation']=OPERATIONS[6]
        st.session_state['u3x_poles']=data['servo']
    elif data.get('K'):
        st.session_state['u3x_operation']=OPERATIONS[4]
        st.session_state['u3x_poles']=data['K']
    else:
        st.session_state['u3x_operation']=OPERATIONS[0]
        st.session_state['u3x_poles']=''
    st.session_state.pop('u3x_individual_result',None)


def _preview():
    which=st.session_state['u3x_rep']
    if which==REPRESENTATIONS[2]:
        num=coefficients(st.session_state.get('u3x_num',''))
        den=coefficients(st.session_state.get('u3x_den',''))
        if not den or den[0]==0:raise ValueError('Denominador nulo.')
        S=sp.Symbol('s')
        st.latex('G(s)=\\frac{'+sp.latex(sp.Poly.from_list(num,S).as_expr())+'}{'+sp.latex(sp.Poly.from_list(den,S).as_expr())+'}')
    else:
        names=('G','H','C') if which==REPRESENTATIONS[0] else ('A','B','C')
        mats=[matrix(st.session_state.get('u3x_'+name,'')) for name in names]
        c=st.columns([2,1,2]);
        for col,name,val in zip(c,names,mats):col.latex(name+'='+sp.latex(val))


def _signature():
    names=['u3x_list','u3x_operation','u3x_rep','u3x_T','u3x_num','u3x_den','u3x_poles']+['u3x_'+x for x in ('A','B','C','G','H')]
    return tuple(str(st.session_state.get(k,'')) for k in names)


def _build_individual():
    label=st.session_state['u3x_list'];which=st.session_state['u3x_rep'];op=st.session_state['u3x_operation']
    sections=[];T=st.session_state['u3x_T']
    A=B=C=None;d=None;f=None
    if which==REPRESENTATIONS[2]:
        f=canonical(coefficients(st.session_state['u3x_num']),coefficients(st.session_state['u3x_den']),
                    form='observável' if op==OPERATIONS[3] else 'controlável')
        A,B,C=f.A,f.B,f.C
        sections.append(s('Forma canônica da planta',canonical_steps(f)))
    elif which==REPRESENTATIONS[1]:
        A,B,C=[matrix(st.session_state['u3x_'+k]) for k in ('A','B','C')]
        sections.append(s('Dados contínuos',system_steps(A,B,C,'A')))
    else:
        G,H,C=[matrix(st.session_state['u3x_'+k]) for k in ('G','H','C')]
        sections.append(s('Dados discretos',system_steps(G,H,C)))
    if op in (OPERATIONS[2],OPERATIONS[3]):
        if f is None: raise ValueError('Para forma canônica, selecione função de transferência G(s).')
    elif which!=REPRESENTATIONS[0]:
        d=zoh(A,B,C,T)
        G,H,C=d.G,d.H,d.C
        sections.append(s('Discretização ZOH da planta',zoh_steps(d)))
    if op==OPERATIONS[0]:
        sections.append(s('Análise discreta completa',analysis_steps(G,H,C),analyze(G,H,C).eigenvalues))
    elif op==OPERATIONS[1]:
        if which==REPRESENTATIONS[0]:raise ValueError('Para discretizar, selecione matrizes contínuas ou G(s).')
    elif op==OPERATIONS[4] or op==OPERATIONS[5]:
        kind='K' if op==OPERATIONS[4] else 'L'
        target=poles(st.session_state['u3x_poles'],G.rows)
        design=allocate(G,H,C,target,kind)
        sections.append(s('Projeto de '+('realimentação discreta' if kind=='K' else 'observador discreto'),
                            placement_steps(design,kind),design.eigenvalues))
    elif op==OPERATIONS[6]:
        target=poles(st.session_state['u3x_poles'],G.rows+1)
        try:
            d=servo(G,H,C,target)
            sections.append(s('Seguidor de referência para degrau',servo_steps(d),d.eigenvalues))
        except ValueError as exc:
            n=G.rows
            Ghat=sp.zeros(n+1);Ghat[:n,:n]=G;Ghat[:n,n:n+1]=H
            E=sp.zeros(n+1,1);E[-1,0]=1
            W=sp.Matrix.hstack(*(Ghat**i*E for i in range(n+1)))
            sections.append(s('Verificação de possibilidade do seguidor',[
                h('1. Formação do sistema aumentado'),e('\\widehat G',Ghat),e('\\widehat H',E),
                h('2. Teste de controlabilidade'),e('W_c',W),m(rf'\\operatorname{{posto}}(W_c)={W.rank()}<{n+1}'),
                warning(f'Não é possível alocar todos os polos especificados: {exc}')]))
    title='Operação individual — '+op
    return custom_document(title,sections,label)


def _complete_mode(label):
    key=f'u3x_complete_{label}'
    selected=st.selectbox('Preset por questão',list(TITLES[label]),format_func=lambda n:TITLES[label][n],key=key)
    st.caption('O preset inclui todos os subitens solicitados, com dados originais conferidos uma única vez.')
    try: doc=_complete(label,selected)
    except (ValueError,ArithmeticError,sp.SympifyError) as exc:
        st.error(f'Não foi possível concluir: {exc}');return
    _downloads(doc,f'{label}_Questao_{selected}')
    with st.container(border=True):
        st.subheader('Resolução completa da questão')
        _sections(doc)


def _individual_mode(label):
    if st.session_state.get('u3x_active_list')!=label:
        st.session_state['u3x_preset']=next(iter(TITLES[label]))
        _preset_changed()
        st.session_state['u3x_active_list']=label
    st.markdown('#### Entrada do problema')
    p1,p2=st.columns([3,1])
    with p1:
        st.selectbox('Preset opcional',list(TITLES[label]),format_func=lambda n:TITLES[label][n],key='u3x_preset')
    with p2:
        st.write('')
        if st.button('Preencher campos',use_container_width=True,key='u3x_fill'):
            _preset_changed();st.rerun()
    st.selectbox('Operação',OPERATIONS,key='u3x_operation')
    st.radio('Representação de entrada',REPRESENTATIONS,horizontal=True,key='u3x_rep')
    rep=st.session_state['u3x_rep']
    if rep==REPRESENTATIONS[2]:
        a,b=st.columns(2)
        a.text_input('Numerador G(s) — coeficientes decrescentes',key='u3x_num')
        b.text_input('Denominador G(s) — coeficientes decrescentes',key='u3x_den')
    else:
        names=('G','H','C') if rep==REPRESENTATIONS[0] else ('A','B','C')
        st.caption('Uma linha por linha de texto; separar elementos com ponto e vírgula. Aceita frações 1/3 e decimais 0,1.')
        st.text_area(f'Matriz {names[0]}',key='u3x_'+names[0],height=110)
        a,b=st.columns(2)
        a.text_area(f'Matriz {names[1]} — vetor coluna',key='u3x_'+names[1],height=90)
        b.text_area('Matriz C — vetor linha',key='u3x_C',height=90)
    if rep!=REPRESENTATIONS[0]:st.number_input('Período de amostragem T (s)',min_value=0.001,format='%.4g',key='u3x_T')
    if st.session_state['u3x_operation'] in OPERATIONS[4:]:
        st.text_input('Polos desejados (separados por ;)',key='u3x_poles',
          help='Exemplos: 0.25+0.5i; 0.25-0.5i ou 0.5+0.2i; 0.5-0.2i; -0.1')
    with st.expander('Conferir função ou matrizes interpretadas',expanded=True):
        try:_preview()
        except Exception as exc:st.warning(str(exc))
    if st.button('Resolver operação',type='primary',use_container_width=True,key='u3x_resolve'):
        try:st.session_state['u3x_individual_result']=(_build_individual(),_signature())
        except (ValueError,sp.SympifyError,ArithmeticError) as exc:
            st.session_state.pop('u3x_individual_result',None);st.error(f'Falha na resolução: {exc}')
    result=st.session_state.get('u3x_individual_result')
    if result is None:return
    doc,signature=result
    if signature!=_signature():
        st.info('Dados alterados: clique novamente em Resolver operação para atualizar.');return
    st.divider();_downloads(doc,f'{label}_Operacao_Individual')
    with st.container(border=True):
        st.subheader('Resolução — contas principais')
        _sections(doc,skip_data=True)


def render_u3_discrete_view(selected_label=None):
    st.subheader('Resolução — '+('Lista 3' if selected_label=='U3L3' else 'Lista 4' if selected_label=='U3L4' else 'Listas 3 e 4'))
    st.caption('Fluxo de estudo da U2: preset editável, operação, conferência, desenvolvimento e PDF/HTML completo.')
    if selected_label in LISTS:
        st.session_state['u3x_list']=selected_label
        selected=selected_label
    else:
        selected=st.radio('Lista',list(LISTS),format_func=lambda x:LISTS[x],horizontal=True,key='u3x_list')
    action=st.radio('Modo de resolução',['Questão completa (recomendado)','Operação individual (editável)'],
                    horizontal=True,key='u3x_scope')
    if action.startswith('Questão completa'):_complete_mode(selected)
    else:_individual_mode(selected)
    st.divider()
    with st.expander('Exportação da lista inteira em ZIP — PDFs e HTMLs',expanded=False):
        n=len(TITLES[selected]);st.caption(f'Entrega em um único arquivo: {n} PDFs + {n} HTMLs.')
        if st.button('Preparar pacote completo da lista',key='u3x_prepare_zip'):
            with st.spinner('Gerando e conferindo os arquivos...'):
                st.session_state['u3x_zip_cache']=(selected,_zip(selected))
        stored=st.session_state.get('u3x_zip_cache')
        if stored and stored[0]==selected:
            st.download_button('Baixar ZIP completo',stored[1],file_name=f'{selected}_PDF_HTML_Completo.zip',
                               mime='application/zip',use_container_width=True,key='u3x_zip_download')