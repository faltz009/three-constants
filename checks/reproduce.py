"""Independent arithmetic for the research archive. Python 3, standard library.
Run in a working directory to create the CSV files there.
Physical inputs: https://physics.nist.gov/cuu/Constants/Table/allascii.txt (2022).
Mass tables: Alves da Silva and Senchal, The Shape of Reality, pp. 24–27.
Keep the historical table inputs separate from the CODATA comparison.
"""
from math import pi as p, log, sqrt, exp, expm1, fsum, lgamma
from fractions import Fraction as F
from itertools import combinations_with_replacement
import csv
from statistics import geometric_mean

def table(name, columns, rows):
    with open(name+'.csv','w',encoding='utf-8',newline='') as f:
        w=csv.writer(f)
        w.writerow(columns.split())
        w.writerows(rows)

def mass_tables():
    # In paper order. The last group uses MeV, including a second Z proposal.
    a = log(4*p)
    entries = [
    ('Electron',1,'reference',1,None),
    ('Muon',206.768,'3π⁴/√2',3*p**4/sqrt(2),206.636),
    ('Tau',3477.23,'3π²(12π² − 1)',3*p**2*(12*p**2-1),3477.12),
    ('Proton',1836.15,'6π⁵',6*p**5,1836.12),
    ('Neutron',1838.68,'6π⁵ + ln(4π)',6*p**5+a,1838.65),
    ('Pion neutral',264.14,'29π² − 7π',29*p**2-7*p,264.23),
    ('Pion charged',273.13,'28π² − π',28*p**2-p,273.21),
    ('Kaon neutral',973.80,'33π³ − 5π²',33*p**3-5*p**2,973.86),
    ('Kaon charged',966.10,'33π³ − 18π',33*p**3-18*p,966.66),
    ('Strange',182.78,'6π³ − π',6*p**3-p,182.90),
    ('Charm',2485.33,'26π⁴ − 15π',26*p**4-15*p,2485.51),
    ('Bottom',8180.06,'28π⁵ − 4π⁴',28*p**5-4*p**4,8178.91),
    ('Top',338529,'112π⁷',112*p**7,338273),
    ('W',157294,'52π⁷ + ln(4π)',52*p**7+a,157058),
    ('Z',178449,'59π⁷ + ln(4π)',59*p**7+a,178200),
    ('Higgs',245108,'81π⁷ + ln(4π)',81*p**7+a,244646)]
    harmonics=[
    ('Proton',938.27,'6π⁵',6*p**5,938.26),
    ('Σ⁰',1192.64,'24π⁴',24*p**4,1194.62),
    ('D±',1869.66,'12π⁵',12*p**5,1876.51),
    ('J/ψ',3096.90,'2π⁷',2*p**7,3086.73),
    ('Z',91188,'6π⁹',6*p**9,91394)]
    rows=[]
    low, heavy, extra = [], [], []
    for data,unit,scale in [(entries,'m_e',1),(harmonics,'MeV',0.51099895069)]:
        for name,ref,expr,num,shown in data:
            value=num*scale
            error=100*(value/ref-1)
            rows.append([name,unit,ref,expr,shown,round(value,9),round(error,9)])
            if expr != 'reference':
                group = extra if unit == 'MeV' else (heavy if 'π⁷' in expr else low)
                group.append((name,abs(error)))
    table('masses','particle unit paper_reference expression printed_value recalculated signed_percent_vs_paper_reference',rows)
    # The paper groups the four pi^7 terms together. The separate MeV
    # demonstration repeats the proton and proposes a second Z formula.
    assert {name for name,_ in heavy} == {'Top','W','Z','Higgs'}
    assert (len(low),len(extra)) == (11,5)
    printed = [0.064,0.003,0.002,0.0019,0.032,0.027,0.006,0.058,0.064,0.007,0.014]
    groups = [
        ('Below heavy quartet',low),
        ('Same sample using published error column',list(zip([name for name,_ in low],printed,strict=True))),
        ('Heavy quartet',heavy),('All electron ratios',low+heavy),
        ('Separate harmonic examples in MeV',extra),
        ('All comparisons including repeated proton and Z',low+heavy+extra)]
    summary=[]
    for label,group in groups:
        mean=geometric_mean(err for _,err in group)
        summary.append((label,len(group),round(mean,10),' | '.join(name for name,_ in group)))
        print(f'{label} (n={len(group)}) {mean:.8f}%')
    table('mass-summary','sample comparisons geometric_mean_absolute_percent particles',summary)

def constants():
    A,P,G=137.035999177,1836.152673426,6.67430e-11
    H=log(sqrt(6.62607015e-34*299792458/(2*p*G))/9.1093837139e-31)
    z=fsum(j**-5 for j in range(1,100001))
    b=9*p**5/exp(3)
    a1=b-log(9/4)/(3*p)
    p1=6*p**5+z/30
    h1=3*b/8+z/10
    # Self-consistent alpha, coefficients identified after inspecting residuals.
    a2=a1
    for _ in range(12): a2=a1-(64/a2**2+88/a2**3)/(3*p)
    h2=h1+61/a2**2-10/a2**3
    table('constants','stage inverse_alpha mp_over_me ln_planck_over_electron delta_inverse_alpha_ppb delta_mass_ppb implied_delta_G_ppm',[
        (label,a,m,h,1e9*(a/A-1),1e9*(m/P-1),1e6*expm1(2*(H-h)))
        for label,a,m,h in [('CODATA 2022',A,P,H),('leading',b,6*p**5,3*b/8),('first corrections',a1,p1,h1),('residual based',a2,p1,h2)]])
    assert abs(p1-1836.15267297019)<1e-10 and abs(H-51.52783999439)<1e-11
    print('Proton correction, reduction factor and remaining discrepancy in standard uncertainties:',(P-6*p**5)/(P-p1),(p1-P)/3.2e-8)

def charges():
    def differences(seq):
        return tuple(sum(b-a==k for a in seq for b in seq) for k in range(4))
    # One step is 1/3. All pairwise separations are multiples of that unit.
    q=(0,0,0,1,1,1,3,3)
    gaps=differences(q)
    alternatives=[(0,)+m+(3,) for m in combinations_with_replacement(range(4),6)
                  if differences((0,)+m+(3,))==gaps]
    assert alternatives==[q,(0,0,2,2,2,3,3,3)]
    rows=[]
    for name,v in [('displayed Q',q),('reflection',alternatives[1]),('comparison',(0,0,0,1,1,2,2,3))]:
        rows.append([name,' '.join(map(str,v)),str(F(sum(v),3)),sum(x!=0 for x in v),*differences(v)])
    table('charges','case weights_in_thirds trace rank zero_pairs gap_1over3 gap_2over3 gap_1',rows)

def projection():
    # Uniform surface on the sphere of radius sqrt(n). Integrate with x=sqrt(n)*sin(t).
    from math import sin,cos,erf
    rows=[]
    for n in [3,4,5,10,20,50,100,1000]:
        norm=exp(lgamma(n/2)-lgamma((n-1)/2))/sqrt(p)
        h=p/20000
        # Composite Simpson quadrature keeps the endpoint error small for n=3.
        def weight(i):
            return 1 if abs(i)==10000 else 4 if i%2 else 2
        xs=[(sqrt(n)*sin(h*i),norm*cos(h*i)**(n-2)*h*weight(i)/3)
            for i in range(-10000,10001)]
        mass,variance,fourth=[fsum(w*x**k for x,w in xs) for k in (0,2,4)]
        exact=3*n/(n+2)
        assert max(abs(1-mass),abs(variance-1),abs(fourth-exact))<1e-9
        rows.append((n,0.5**n,norm/sqrt(n),mass,variance,fourth,exact))
    table('projection','dimension solid_fraction_inside_half_radius surface_density_at_zero integrated_mass second_moment fourth_moment predicted_fourth',rows)
    # Compare independent repeats with readings of one perfectly correlated trait.
    table('normality','criterion traits one_trait all_independent all_identical',[
        (label,n,prob,prob**n,prob)
        for label,prob in [('one standard deviation',erf(1/sqrt(2))),
                           ('central 95 percent',0.95)]
        for n in (1,2,5,10,100)])
if __name__=='__main__':
    mass_tables()
    constants()
    charges()
    projection()
