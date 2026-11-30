"""Assembled 25-trial temporal dataset (log ratio y, sampling variance V, year, B).
Reconstructed from meta19 Supplement (9 historical arm-level, 4 Cochrane PF, contemporary audit)
and the main text (Agouropoulos/Oliveira/Jiang/Wu/Turska-Szybka). PF-only trials are bridged to a
pseudo log-ratio with a wide SE. APPROXIMATE: not the authors' frozen CSV."""
import numpy as np
C0, C1 = np.log(4.7), 0.91
def taylor_V(xT,xC,nT,nC):
    sT2=np.exp(C0+C1*np.log(xT)); sC2=np.exp(C0+C1*np.log(xC))
    return sT2/(nT*xT**2)+sC2/(nC*xC**2)

# name, year, y(logratio), SE, B
ROWS = [
 ("Koch",1975,-1.4917,0.5581,0), ("Modeer",1984,-0.3920,0.1675,0),
 ("Holm",1984,np.log(1-0.52),0.078/(1-0.52),0),      # bridged PF 0.52
 ("Clark",1985,-0.2467,0.1100,0), ("Tewari",1990,-1.3679,0.4745,0),
 ("Borutta",1991,np.log(1-0.33),0.106/(1-0.33),0),   # bridged PF 0.33
 ("Bravo",1997,-0.5557,0.1246,0), ("Skold",2005,-0.8509,0.1924,0),
 ("Hardman",2007,np.log(1-0.33),0.451/(1-0.33),0),   # bridged PF 0.33 (reported -0.18)
 ("Tagliaferro",2011,-0.5465,0.4222,1), ("Milsom",2011,0.0465,0.1567,0),
 ("Gugwad",2011,np.log(1-0.45),0.80,0),              # bridged PF 0.45 (reported 1.88), wide SE
 ("Arruda",2012,-0.5156,0.1180,0),
 # contemporary
 ("Agouropoulos",2014,0.05,0.25,1),                  # ~no benefit, clustered (USPSTF)
 ("Oliveira",2014,np.log(1-0.28),0.20,0),            # PF 28% placebo control
 ("Jiang",2014,np.log(2.0),0.65,1),                  # rounded 0.2/0.1, rounding-inflated SE
 ("Munoz",2018,np.log(1.6/2.1),np.sqrt(2.4**2/(131*1.6**2)+2.5**2/(144*2.1**2)),1),
 ("Latifi",2019,np.log(5.2/10.1),np.sqrt(10.5**2/(218*5.2**2)+12.9**2/(209*10.1**2)),0),
 ("McMahon",2020,0.0,np.sqrt(5.9**2/(577*3.5**2)+4.9**2/(573*3.5**2)),1),
 ("Wu",2020,np.log(1.46/1.85),np.sqrt(taylor_V(1.46,1.85,853,895)),1),         # no SD -> Taylor
 ("TurskaSzybka",2021,np.log(2.2/3.3),np.sqrt(taylor_V(2.2,3.3,60,53)),1),     # no SD -> Taylor
 ("Wang",2022,np.log(0.38/0.61),np.sqrt((1.21**2/(2385*0.38**2)+1.60**2/(2620*0.61**2))*(1+39*0.20)),0),
 ("Jayasinghe",2022,np.log(1.50/1.97),np.sqrt(taylor_V(1.50,1.97,162,161)),0), # no SD -> Taylor
 ("Zeng",2025,np.log(2.05/1.96),np.sqrt(2.64**2/(79*2.05**2)+2.56**2/(80*1.96**2)),1),
 ("Ghasemi",2025,np.log(0.2/0.8),np.sqrt(0.1077*(1+87*0.05)),1),               # cluster, 6mo
]
def load():
    name=[r[0] for r in ROWS]; year=np.array([r[1] for r in ROWS],float)
    y=np.array([r[2] for r in ROWS]); se=np.array([r[3] for r in ROWS])
    B=np.array([r[4] for r in ROWS],float); t=(year-2000)/10
    return dict(name=name, year=year, t=t, y=y, V=se**2, B=B)

if __name__=="__main__":
    d=load()
    print("25 trials assembled. historical=13 contemporary=12; B=1:",int(d["B"].sum()))
    for i,n in enumerate(d["name"]):
        print(f"  {n:13s} {int(d['year'][i])}  y={d['y'][i]:+.3f}  SE={np.sqrt(d['V'][i]):.3f}  B={int(d['B'][i])}")
