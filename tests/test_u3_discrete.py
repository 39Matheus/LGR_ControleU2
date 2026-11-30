"""Cobertura das U3L3/U3L4 e do fluxo PDF/HTML/ZIP; compara o gabarito manuscrito."""
from io import BytesIO
from zipfile import ZipFile
import sympy as sp
import pytest
from core.u3_discrete import (Z, analyze, allocate, canonical, matrix, poles, servo, zoh)
from core.u3_discrete_questions import L3_PRESETS,L4_PRESETS,solve_question,TITLES
from reports.u3_discrete_export import build_pdf,build_html,build_list_zip


def test_l3q1_colleague_stability_control_and_observability():
    p=L3_PRESETS[1]
    a=analyze(p['G'],p['H'],p['C'])
    assert a.W == sp.Matrix([[1,sp.Rational(101,100)],[sp.Rational(1,10),sp.Rational(51,100)]])
    assert a.O == sp.Matrix([[1,1],[sp.Rational(3,2),sp.Rational(1,5)]])
    assert a.W.det()==sp.Rational(409,1000)
    assert a.O.det()==sp.Rational(-13,10)
    assert not a.stable and a.controllable and a.observable
    assert abs(max(abs(p) for p in a.eigenvalues)-1.05249378)<1e-7


def test_l3q2_colleague_feedback_and_observer_gains():
    p=L3_PRESETS[2]
    k=allocate(p['G'],p['H'],p['C'],poles(p['K'],3),'K')
    l=allocate(p['G'],p['H'],p['C'],poles(p['L'],3),'L')
    for got,expected in zip(k.gain,[-15.26471565,22.16650794,1.358250679]):
        assert abs(float(got)-expected)<1e-6
    for got,expected in zip(l.gain,[-1.3567,.8794469074,-2.0545674724]):
        assert abs(float(got)-expected)<1e-6
    assert k.actual == sp.expand(sp.prod(Z-x for x in poles(p['K'],3)))
    assert l.actual == sp.expand(sp.prod(Z-x for x in poles(p['L'],3)))


def test_l3q3_zoh_and_design():
    p=L3_PRESETS[3]
    d=zoh(p['A'],p['B'],p['C'],p['T'])
    assert d.G==sp.Matrix([[1,1],[0,1]])
    assert d.H==sp.Matrix([sp.Rational(1,2),1])
    k=allocate(d.G,d.H,d.C,poles(p['K'],2),'K')
    l=allocate(d.G,d.H,d.C,poles(p['L'],2),'L')
    assert k.actual==Z**2-Z/2+sp.Rational(5,16)
    assert l.actual==Z**2-sp.Rational(1,4)


def test_l4q1_canonical_zoh_servo():
    p=L4_PRESETS[1]
    realization=canonical(p['num'],p['den'])
    assert realization.A==sp.Matrix([[0,1],[0,-1]])
    assert realization.B==sp.Matrix([0,1])
    assert realization.C==sp.Matrix([[-2,3]])
    d=zoh(realization.A,realization.B,realization.C,1)
    assert sp.simplify(d.G[0,1]-(1-sp.exp(-1)))==0
    assert sp.simplify(d.H[0]-sp.exp(-1))==0
    follower=servo(d.G,d.H,d.C,poles(p['servo'],3))
    assert follower.actual==Z**3-sp.Rational(9,10)*Z**2+sp.Rational(19,100)*Z+sp.Rational(29,1000)
    assert follower.dc_gain==1
    assert all(abs(q)<1 for q in follower.eigenvalues)


def test_l4q2_correctly_reports_impossible_servo():
    p=L4_PRESETS[2]
    with pytest.raises(ValueError,match='posto\\(Wc\\)=3 < 4'):
        servo(p['G'],p['H'],p['C'],poles(p['servo'],4))
    doc=solve_question('U3L4',2)
    assert any(step.kind=='warning' and 'não é controlável' in step.value
               for part in doc.sections for step in part.steps)


def test_poles_with_decimal_comma_and_conjugate():
    assert poles('0,5+0,2i;0,5-0,2i;-0,1')==(sp.Rational(1,2)+sp.I/5,
          sp.Rational(1,2)-sp.I/5,-sp.Rational(1,10))
    with pytest.raises(ValueError,match='conjugados'):
        poles('0,5+0,2i; -0,1')


@pytest.mark.parametrize('label,count', [('U3L3',3),('U3L4',2)])
def test_question_documents_and_export(label,count):
    for i in range(1,count+1):
        doc=solve_question(label,i)
        assert doc.list_label==label
        assert len(doc.sections)>=2
        pdf=build_pdf(doc);html=build_html(doc)
        assert pdf.startswith(b'%PDF-') and len(pdf)>4000
        assert b'MathJax' in html
        assert label.encode() in html
    with ZipFile(BytesIO(build_list_zip(label,solve_question,count))) as arc:
        assert sorted(arc.namelist())==sorted(f'{label}_Questao_{i}.{ext}' for i in range(1,count+1) for ext in ('pdf','html'))


def test_all_four_lists_zip_includes_13_pdfs_and_13_htmls():
    # Executado na suíte completa do repositório, juntamente aos módulos antigos.
    from reports.u3_all_lists import build_u3_all_lists_zip
    with ZipFile(BytesIO(build_u3_all_lists_zip())) as arc:
        names=arc.namelist()
        assert len(names)==26
        assert sum(name.endswith('.pdf') for name in names)==13
        assert sum(name.endswith('.html') for name in names)==13
        assert all(f'{label}/{label}_Questao_1.pdf' in names for label in ('U3L1','U3L2','U3L3','U3L4'))


def test_streamlit_cached_exports_accept_documents_and_keep_results_separate():
    """Regressão: Streamlit não conseguia gerar PDF/HTML na L3 e na L4."""
    from dataclasses import replace
    from ui.u3_discrete_view import _pdf, _html, _document_signature

    l3 = solve_question('U3L3', 1)
    l4 = solve_question('U3L4', 2)
    assert _document_signature(l3) != _document_signature(l4)

    pdf_l3 = _pdf(l3)
    pdf_l4 = _pdf(l4)
    html_l3 = _html(l3)
    html_l4 = _html(l4)

    assert pdf_l3.startswith(b'%PDF-')
    assert pdf_l4.startswith(b'%PDF-')
    assert b'U3L3' in html_l3 and b'U3L4' in html_l4
    assert html_l3 != html_l4
    assert _pdf(l3) == pdf_l3  # segunda chamada usa cache corretamente
    assert _html(l4) == html_l4

    edited = replace(l3, title=l3.title + ' (dados alterados)')
    assert _document_signature(edited) != _document_signature(l3)
    assert b'dados alterados' in _html(edited)


def test_streamlit_cache_signature_includes_math_steps_and_charts():
    """Não reutilizar relatórios se o usuário editar matrizes, polos ou etapas."""
    from dataclasses import replace
    from ui.u3_discrete_view import _document_signature

    original = solve_question('U3L3', 1)
    first = original.sections[0]
    changed_step = replace(first.steps[0], value='Matriz G alterada')
    changed_first = replace(first, steps=(changed_step,) + first.steps[1:])
    edited = replace(original, sections=(changed_first,) + original.sections[1:])
    assert _document_signature(edited) != _document_signature(original)

    with_chart = next(section for section in original.sections if section.chart)
    new_chart = replace(with_chart, chart=tuple(with_chart.chart) + (99,))
    sections = tuple(new_chart if section is with_chart else section for section in original.sections)
    chart_edited = replace(original, sections=sections)
    assert _document_signature(chart_edited) != _document_signature(original)
