#!/usr/bin/env python3
"""Render 200-km map from the verified V3.1 result ZIP."""
import argparse,zipfile,hashlib
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize,TwoSlopeNorm
from matplotlib.collections import PatchCollection
from matplotlib.patches import Rectangle
from mpl_toolkits.basemap import Basemap
p=argparse.ArgumentParser();p.add_argument("zip");p.add_argument("output");a=p.parse_args()
zpath=Path(a.zip)
assert hashlib.sha256(zpath.read_bytes()).hexdigest()=="c0f15bf7abe727fe8996b0bf4adc6222731e17aed0f2ad14bf69b92d6b2933be"
with zipfile.ZipFile(zpath) as z:d=pd.read_csv(z.open("architecture_grid_200km.csv"))
fig,axs=plt.subplots(2,2,figsize=(15,8.3),layout="constrained")
params=[("known_species","A  |  Trait-known frog richness","viridis",Normalize(0,d.known_species.max()),"Species per cell"),("architecture_richness","B  |  External architecture richness","viridis",Normalize(0,10),"Documented structural types"),("family_range_delta_architecture_richness","C  |  Architecture richness relative to null","RdBu_r",TwoSlopeNorm(vmin=-3,vcenter=0,vmax=3),"Observed − expected types"),("coverage","D  |  Trait coverage","cividis",Normalize(0,1),"Fraction of range-listed species")]
for ax,(key,title,cmap,norm,label) in zip(axs.ravel(),params):
 m=Basemap(projection="cea",lat_ts=30,llcrnrlon=-180,urcrnrlon=180,llcrnrlat=-67,urcrnrlat=82,ellps="WGS84",resolution="c",ax=ax)
 m.drawmapboundary(fill_color="#f7f8fa",linewidth=.5,color="#aab3bd");m.fillcontinents(color="#e5e6e7",lake_color="#f7f8fa",zorder=1);m.drawcoastlines(color="#818991",linewidth=.35,zorder=2)
 x,y=m(d.lon.to_numpy(),d.lat.to_numpy());ps=[Rectangle((a-100000,b-100000),200000,200000) for a,b in zip(x,y)]
 pc=PatchCollection(ps,cmap=cmap,norm=norm,edgecolor="none",linewidths=0,zorder=3);pc.set_array(d[key].to_numpy());ax.add_collection(pc)
 ax.set_title(title,loc="left",fontsize=12,pad=8,fontweight="semibold")
 cb=fig.colorbar(pc,ax=ax,orientation="horizontal",fraction=.05,pad=.035,aspect=32,extend="both" if key.startswith("family_range") else "neither");cb.set_label(label,fontsize=9);cb.ax.tick_params(labelsize=8)
fig.suptitle("Potential reproductive architecture of frog assemblages",fontsize=20,fontweight="bold")
fig.text(.5,-.027,"Historical range-center grid (200 km, EPSG:6933); 1,135 cells with ≥5 trait-known species. Grey land = not assessed. Null: within family × range-size bin (499 shuffles). Not observed nests.",ha="center",fontsize=9,color="#4b5563")
fig.savefig(a.output,dpi=170,bbox_inches="tight",pad_inches=.18)
