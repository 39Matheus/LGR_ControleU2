"""Pacote único opcional com as quatro listas da Unidade 3, sem alterar módulos legados."""
from io import BytesIO
from zipfile import ZipFile,ZIP_DEFLATED

from core.u3_discrete_questions import solve_question
from reports.u3_discrete_export import build_pdf,build_html


def build_u3_all_lists_zip():
    from core.state_space_questions import solve_full_question as u3l1
    from core.state_space_u3l2_questions import solve_full_question as u3l2
    from reports.state_space_export import build_state_space_pdf,build_state_space_html
    out=BytesIO()
    with ZipFile(out,'w',ZIP_DEFLATED) as z:
        for label,count,solve in [('U3L1',4,u3l1),('U3L2',4,u3l2)]:
            for i in range(1,count+1):
                doc=solve(i)
                path=f'{label}/{label}_Questao_{i}'
                z.writestr(path+'.pdf',build_state_space_pdf(doc))
                z.writestr(path+'.html',build_state_space_html(doc))
        for label,count in [('U3L3',3),('U3L4',2)]:
            for i in range(1,count+1):
                doc=solve_question(label,i)
                path=f'{label}/{label}_Questao_{i}'
                z.writestr(path+'.pdf',build_pdf(doc))
                z.writestr(path+'.html',build_html(doc))
    return out.getvalue()