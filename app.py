"""Navegação consolidada sem remover qualquer calculadora pré-existente."""
import warnings
import streamlit as st

from ui.main_view import render_main_view
from ui.state_space_view import render_state_space_view
from ui.state_space_u3l2_view import render_state_space_u3l2_view
from ui.u3_discrete_view import render_u3_discrete_view
from reports.u3_all_lists import build_u3_all_lists_zip

warnings.filterwarnings('ignore')
st.set_page_config(page_title='Calculadora de Sistemas de Controle — U2 e U3', layout='wide')
st.title('Calculadora — Projeto de Sistemas de Controle')
st.caption('U2: LGR e discretização contínua · U3: espaço de estados, observadores, ZOH e seguidores de referência.')

unit=st.radio('Unidade de estudo',['Unidade 3 — Listas 1 a 4','Unidade 2 — LGR e discretização'],
              horizontal=True,key='unit_study')
if unit.startswith('Unidade 2'):
    render_main_view()
else:
    list_name=st.radio('Lista da Unidade 3', ['Lista 1','Lista 2','Lista 3','Lista 4'],horizontal=True,key='selected_u3_list')
    if list_name=='Lista 1':
        render_state_space_view()
    elif list_name=='Lista 2':
        render_state_space_u3l2_view()
    else:
        render_u3_discrete_view('U3L3' if list_name=='Lista 3' else 'U3L4')
    with st.expander('Pacote opcional — todas as 4 listas da Unidade 3', expanded=False):
        st.caption('Inclui os relatórios completos das 13 questões: 13 PDFs e 13 HTMLs, em pastas separadas por lista. Geração sob demanda.')
        @st.cache_data(show_spinner=False)
        def _u3_all():
            return build_u3_all_lists_zip()
        if st.button('Preparar ZIP de todas as listas',key='all_u3_prepare'):
            with st.spinner('Gerando os documentos das quatro listas...'):
                st.session_state['all_u3_zip_data']=_u3_all()
        if st.session_state.get('all_u3_zip_data'):
            st.download_button('Baixar ZIP de todas as listas da U3',
                data=st.session_state['all_u3_zip_data'], file_name='U3_Listas_1_2_3_4_Completas.zip',
                mime='application/zip',use_container_width=True,key='all_u3_zip_download')