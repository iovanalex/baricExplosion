"""
Model 1D advecție-dispersie (soluție analitică) Sava -> Dunăre -> Baziaș.
Emisie NORMALIZATĂ: 1 kg deversat instantaneu la Barič (t=0 = 02:40 UTC 12.12).
Debite: GloFAS (Open-Meteo flood API), medii 12-15 dec: Sava la Barič ≈1080 m³/s, Dunărea în aval ≈2700 m³/s.
Geometria (lățime, adâncime) și distanțele sunt estimări -> trei scenarii.
"""
import numpy as np, csv

QS, QD = 1080., 2700.
SC = {  #            Sava: W, h      Dunăre: W, h      dist Barič->confluență (km)
  'rapid':   dict(Ws=250, hs=5, Wd=600, hd=8,  Ls=27),
  'central': dict(Ws=300, hs=6, Wd=750, hd=10, Ls=32),
  'lent':    dict(Ws=350, hs=7, Wd=900, hd=12, Ls=37),
}
PTS = [  # (nume, km în aval de confluență pe Dunăre; negativ = pe Sava, km în aval de Barič)
  ('Sava - Makiš/Ada Ciganlija (prize Belgrad)', ('S', -12)),
  ('Confluența Sava-Dunăre (Belgrad)', ('D', 0)),
  ('Dunăre - Pančevo', ('D', 16)),
  ('Dunăre - Smederevo', ('D', 54)),
  ('Dunăre - Baziaș (intrare în România)', ('D', 95)),
]

def fischer(U, W, h):
    us = 0.07*U                       # u*/U ≈ 0.05-0.1 în râuri mari
    DL = 0.011*U**2*W**2/(h*us)       # dispersie longitudinală [m²/s]
    et = 0.6*h*us                     # difuzie transversală
    Lmix = 0.4*U*W**2/et              # lungime de amestec complet (injecție la mal)
    return us, DL, et, Lmix

rows = []
for name, p in SC.items():
    Us = QS/(p['Ws']*p['hs']); Ud = QD/(p['Wd']*p['hd'])
    _, DLs, _, Lms = fischer(Us, p['Ws'], p['hs'])
    _, DLd, _, Lmd = fischer(Ud, p['Wd'], p['hd'])
    As, Ad = p['Ws']*p['hs'], p['Wd']*p['hd']
    print(f"[{name}] Sava U={Us:.2f} m/s D={DLs:.0f} m²/s L_amestec={Lms/1e3:.0f} km | "
          f"Dunăre U={Ud:.2f} m/s D={DLd:.0f} m²/s L_amestec={Lmd/1e3:.0f} km")
    for lbl, (riv, km) in PTS:
        if riv == 'S':
            x = p['Ls']*1e3 + km*1e3; tt = x/Us; sig2 = 2*DLs*tt; A = As
        else:
            xs = p['Ls']*1e3; xd = km*1e3
            ts = xs/Us; td = xd/Ud; tt = ts+td
            # varianțe aditive (în timp), convertite în spațiu la viteza Dunării
            sig_t2 = 2*DLs*ts/Us**2 + 2*DLd*td/Ud**2
            sig2 = sig_t2*Ud**2; A = Ad
        # medie pe secțiune: C = M/(A*sqrt(2π σ²)) ; M = 1 kg = 1e9 µg ; µg/m³ -> µg/L /1000
        Cpk = 1e9/(A*np.sqrt(2*np.pi*sig2))/1000
        dur = 2*np.sqrt(sig2)/(Ud if riv=='D' else Us)/3600   # durata ±1σ a undei
        rows.append(dict(scenariu=name, punct=lbl, sosire_h=round(tt/3600,1),
                         ora_UTC=f"{(2+40/60+tt/3600)%24:04.1f} (+{int((2+40/60+tt/3600)//24)} zile)",
                         varf_ug_L_per_kg=round(Cpk,4), durata_unda_h=round(dur,1)))
for r in rows: print(r)
# deversare continuă 1 kg/h, complet amestecată
print('Continuu 1 kg/h: Sava', round(1e9/3600/QS/1000,4), 'µg/L ; Dunăre după amestec', round(1e9/3600/QD/1000,4), 'µg/L')
with open('rau_rezultate.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0].keys()); w.writeheader(); w.writerows(rows)
