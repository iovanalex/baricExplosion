import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig=plt.figure(figsize=(12.8,7.2),dpi=100,facecolor='#0f1115')
fig.text(0.5,0.70,'Barič explosion – December 12, 2026',color='w',fontsize=30,weight='bold',ha='center')
fig.text(0.5,0.61,'Simulated dispersion of smoke and pollutants: air, ground and rivers (first 96 hours)',color='#bbb',fontsize=15,ha='center')
fig.text(0.5,0.42,'SIMULATION – NOT MEASUREMENTS',color='#ffb347',fontsize=26,weight='bold',ha='center',
         bbox=dict(boxstyle='round,pad=0.6',fc='#2a1d0d',ec='#ffb347',lw=1.5))
fig.text(0.5,0.29,'The amounts released are not public, so all values are relative (per tonne emitted).\n'
         'The map shows where and when pollution travelled, not actual concentrations.\n'
         'For official data and health advice, follow the Serbian authorities.',color='#ddd',fontsize=13,ha='center',va='top',linespacing=1.6)
fig.text(0.5,0.06,'Weather: Open-Meteo  ·  River flow: GloFAS (Copernicus)  ·  Independent model',color='#888',fontsize=10.5,ha='center')
fig.savefig('intro_en.png',dpi=100,facecolor=fig.get_facecolor())
