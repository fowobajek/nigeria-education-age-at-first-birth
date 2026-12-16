"""Reproduce the numeric content of the six article tables from the aggregate R outputs."""
from estimates import *
from dataclasses import dataclass

@dataclass
class Table:
    title:str
    header:list
    body:list
    notes:list
    widths:list
    left:tuple=(0,)
    starts:tuple=()
    bold:tuple=()
    def __post_init__(self):
        assert len(self.widths)==len(self.header)
        assert all(len(r)==len(self.header) for r in self.body)

def table1():
    body=[]
    for yr in [1990,2003,2008,2013,2018,2024]:
        survey=get('round_flow',year=yr)
        count=lambda dec: sum(int(r['n']) for r in rows('main_composition') if int(r['dec'])==dec and int(r['year'])==yr)
        model=sum(int(get('cohort_survey',dec=dec)[str(yr)]) for dec in (1950,1990))
        body.append(['2023–24' if yr==2024 else str(yr)]+[int(survey[k]) for k in ('raw','no_school','no_religion','left')]+[count(1980),count(1990),model])
    body.append(['All rounds']+[sum(r[k] for r in body) for k in range(1,len(body[0]))])
    assert body[-1][1:]==[flow('all',key) for key in ('raw','missing_school','missing_religion','complete')]+[flow(str(dec)+'s','reached20') for dec in (1980,1990)]+[flow('model','complete')]
    return Table('Selection of women from six Nigeria Demographic and Health Surveys and contributions to the two cohort comparisons',
        ['Survey','Interviewed','Schooling missing','Religion missing','Complete records','1980s at 20+','1990s at 20+','Model sample'],
        [[r[0]]+list(map(n,r[1:])) for r in body],
        ['All counts are unweighted. Exclusions were sequential. The ‘Religion missing’ column counts women with a classified schooling measure who lacked religion data. A zero in a cohort column means no eligible respondents in that round.',
        'The two columns labelled 20+ count women born in 1980–89 and 1990–99 who were at least 20 at interview. The model included women born in 1950–59 or 1990–99 at any eligible interview age. The 1990s samples overlap.'],
        [59,62,55,50,59,48,48,55],starts=(6,),bold=(6,))
def table2():
    body=[]
    for area in AREAS:
        for dec in (1980,1990):
            r=ob(dec,'by20',area)
            body.append([LAB[area],str(dec)+'s',n(r['n_obs'])]+[val(ob(dec,out,area)) for out in ['pct_sec']+MET])
    return Table('Schooling at interview and first live birth by age among women interviewed at 20 or older, by birth decade and geopolitical zone',
       ['Area','Birth decade','Women','Schooling (%)','By 15 (%)','By 18 (%)','By 20 (%)','After 15 to 20 (%)'],body,
       ['Numbers of women are unweighted. Percentages use survey weights. Each row has the same denominator for all five percentages. Schooling denotes at least seven completed years or a reported secondary or higher level.',
       'Each milestone includes the month of the indicated birthday. The last column covers the interval after the month of the 15th birthday through the month of the 20th. Its denominator includes women who gave birth earlier. Differences may reflect rounding.'],
       [80,44,52,57,49,49,49,56],starts=(2,4,6,8,10,12),bold=(0,1))
def table3():
    labels=[
       ('early_low','1980s below threshold (%)'),('late_low','1990s below threshold (%)'),('diff_low','Change below threshold'),
       ('early_high','1980s at or above (%)'),('late_high','1990s at or above (%)'),('diff_high','Change at or above'),
       ('diff','Overall change'),('zone_mix','Zone composition'),('within','Change within zones'),
       ('education_mix','Schooling mix within zones'),('within_cells','Within cells, zone first'),
       ('other_education_mix','Schooling composition'),('other_zone_mix','Zone mix within schooling'),('other_within_cells','Within cells, schooling first')]
    body=[[label]+[ci(comp(key,m),sign=not key.startswith(('early_','late_')),sep=', ') for m in MET[:3]] for key,label in labels]
    return Table('First births by attained schooling and a breakdown of the national change between the 1980s and 1990s birth cohorts',
        ['Quantity','By age 15','By age 18','By age 20'],body,
        ['Values in parentheses are pointwise 95% bootstrap intervals. Levels are percentages. All changes and components are in percentage points, subtracting the 1980s cohort from the 1990s cohort among women interviewed at 20 or older.',
        'The first two blocks compare women below and at or above the schooling threshold at interview. In the third block, zone composition and change within zones sum to overall change. Schooling mix within zones and the first within-cell component sum to change within zones.',
        'The final block groups women by schooling first. Its three components sum to overall change. Both within-cell components describe changes in first-birth percentages for the same zone and schooling category. The weights depend on the order of grouping. Rounding can affect sums.'],
        [129,103,103,103],starts=(3,6,11),bold=(6,))
def table4():
    menu=[(RANGE,'Pooled, 20+'),('common2013_24','Shared surveys'),('equal_surveys','Equal survey weights'),('only2024','2023–24 alone'),
          ('age20_24','Ages 20–24'),('age25_29','Ages 25–29'),('age30_34','Ages 30–34'),('matched','Ages 20–27, matched')]
    body=[]
    for k,label in menu:
        if k=='matched': a,b,c=match('by15'),match(),match('by20','Nigeria_fixed_zone')
        else:a,b,c=comp('diff','by15',k),comp('diff','by20',k),comp('within','by20',k)
        body.append([label,n(a['n0']),n(a['n1'])]+[ci(r,sep=', ') for r in (a,b,c)])
    return Table('Sensitivity of national cohort differences to survey coverage, age at interview and the distribution of zones',
         ['Sample','1980s n','1990s n','By age 15','By age 20','By age 20, common zone mix'],body,
         ['Estimates are changes in percentage points (1990s minus 1980s) with pointwise 95% bootstrap intervals in parentheses. Counts are unweighted. The last column uses the arithmetic mean of the two cohort shares for each zone.',
          'Shared surveys were 2013, 2018 and 2023–24. Equal survey weights assigned one third of each cohort’s mass to each shared survey. The other pooled rows retained the original survey weights. Only 2023–24 covered both complete birth decades at age 20 or older in a single survey.',
          'The three five-year bands limit age at interview and can cover different parts of each birth decade. The matched row compares 2008 with 2018 and gives each completed age from 20 to 27 one eighth of each cohort’s weight. Its final column standardises zone shares within each age.'],
         [95,42,42,86,86,87],starts=(4,7),bold=(0,))
def shape(t):
    return get('shape_components',term=t)
def table5():
    labels=[('q00','Earlier pattern, earlier mix'),('q01','Earlier pattern, later mix'),
      ('q10','Later pattern, earlier mix'),('q11','Later pattern, later mix'),
      ('total','Total difference'),('school_late','Mix under later pattern'),('resid_late','Remainder, later pattern'),
      ('school_early','Mix under earlier pattern'),('resid_early','Remainder, earlier pattern'),
      ('order_diff','Difference between orders')]
    body=[]
    for t,label in labels:
        body.append([label]+[ci(r,sign=not t.startswith('q'),sep=', ') for r in (mod(t),shape(t),mod(t,'joint'))])
    if any(r['term']=='ratio' and r['spec']=='school' for r in rows('model_components')):
        body.append(['Ratio (unitless)',ci(mod('ratio'),sign=False,sep=', '),'—','—'])
    return Table('Restricted mean age at first live birth through 30 and two ways of dividing the fitted difference between the 1950s and 1990s birth cohorts',
       ['Predicted mean or contrast','Common age pattern','Separate age patterns','Schooling and union'],body,
       ['Values are years with pointwise 95% bootstrap intervals, except for the unitless ratio. Earlier refers to 1950–59 and later to 1990–99. Pattern identifies the cohort used to predict first births. Mix identifies the cohort used to predict the distribution of schooling, or schooling and recorded union before 18 in the final column.',
        'The first four means are Q₀₀, Q₀₁, Q₁₀ and Q₁₁. The total is Q₁₁ − Q₀₀. The later-pattern component is Q₁₁ − Q₁₀. The earlier-pattern component is Q₀₁ − Q₀₀. Each remainder equals the total less the corresponding component. The difference between orders is the later minus the earlier component.',
        'The working model used a common baseline age curve. The second model allowed a separate curve for each cohort. The joint model retained a common baseline. Only the working model reports the later-pattern component divided by the total, for comparison with the original plan. Dashes denote unreported ratios.'],
       [130,102,103,103],starts=(4,7,9,10),bold=(4,))
def table6():
    body=[]
    for z in ZONES:
        earlier,later=support(1950,z),support(1990,z)
        e,l=[ob(dec,'rm30',z,'age30_34') for dec in (1950,1990)]
        body.append([LAB[z],n(earlier['n']),n(earlier['sec']),n(later['n']),ci(mod('total','zone',z),sep=', '),
                     n(e['n_obs']),n(l['n_obs']),ci(ch('rm30',z,'age30_34',1950),sep=', ')])
    return Table('Zonal differences in restricted mean age at first birth through 30, comparing the 1990s with the 1950s birth cohort',
          ['Zone','1950s n','Met cut-off','1990s n','Modelled difference','1950s at 30–34','1990s at 30–34','Observed difference'],body,
          ['Counts are unweighted. “Met cut-off” gives the number in the 1950s model sample meeting the schooling threshold. Differences are in years, with pointwise 95% bootstrap intervals in parentheses.',
           'The model column uses all eligible interview ages and interactions between zone, cohort and schooling, with standardisation within zone. The last three columns use women aged 30–34 in 1990 and 2023–24. The final column compares survey-weighted means without covariate adjustment, counting women without a birth by 30 at age 30. The unadjusted calculation also set ages below 10.01 years to 10.01.',
           'The two analyses differ in interview age, birth years represented, survey mix and adjustment. Zone is based on residence at interview. The 1990 assignment approximates later zones using historical states.'],
          [72,36,37,42,91,36,35,89])
def generate():
    return [fn() for fn in (table1,table2,table3,table4,table5,table6)]
def export():
    path=SRC/'tables';path.mkdir(exist_ok=True)
    filelist=[]
    for i,t in enumerate(generate(),1):
        with (path/f'table_{i}.csv').open('w',encoding='utf-8',newline='') as h:
            w=csv.writer(h); w.writerow(t.header); w.writerows(t.body)
        filelist.append('## Table '+str(i)+'. '+t.title+'\n\n'+'\n\n'.join(t.notes))
    (path/'README.md').write_text('\n\n'.join(filelist)+'\n',encoding='utf-8')
    record('tables')
if __name__=='__main__': export()
