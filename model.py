"""One-dimensional high-k gate dielectric study (independent educational model).

Run: python model.py
Outputs: figures/*.png and results/*.csv in this directory.
"""
from pathlib import Path
import math
import csv
import numpy as np
import matplotlib.pyplot as plt
from scipy.constants import epsilon_0, e, m_e, hbar

ROOT = Path(__file__).resolve().parent
FIG = ROOT / "figures"
RES = ROOT / "results"
FIG.mkdir(exist_ok=True)
RES.mkdir(exist_ok=True)

# Example parameters from FAU Nanoelectronics, unit 6, exercise A6.
K_SIO2, K_HFO2 = 3.9, 35.0
PHI_SIO2, PHI_HFO2 = 3.5, 1.5  # eV relative to injecting electron
EOT_TARGET = 4.0  # nm
MASS_RATIO = 0.5  # deliberately identical illustrative effective mass
V_REF = 1.6  # V; produces 0.4 V/nm in the 4 nm SiO2 reference

def layer(name, thickness_nm, k, barrier_ev):
    return {"name": name, "d": thickness_nm, "k": k, "phi": barrier_ev}

def eot(layers):
    return K_SIO2 * sum(L["d"]/L["k"] for L in layers)

def capacitance(layers):
    return epsilon_0 / sum(L["d"]*1e-9/L["k"] for L in layers)

def fields(layers, voltage):
    """Field magnitude in V/nm; ideal planar capacitor, no free charge inside."""
    return np.array([voltage/(L["k"]*sum(x["d"]/x["k"] for x in layers))
                     for L in layers])

def profiles(layers, voltage):
    """Return one segment per material; U in eV, x in nm."""
    x0 = v0 = 0.0
    pieces = []
    for L, F in zip(layers, fields(layers, voltage)):
        x = np.linspace(x0, x0+L["d"], 300)
        potential = v0 + F*(x-x0)
        U = L["phi"] - potential
        pieces.append((x, U))
        x0 += L["d"]
        v0 += F*L["d"]
    assert np.isclose(v0, voltage)
    return pieces

def integral_sqrt_barrier(phi, slope, d):
    """Integral sqrt(max(phi - slope*x,0)) dx (sqrt(eV)*nm), exact piecewise."""
    if abs(slope)<1e-12:
        return d*math.sqrt(max(phi,0.0))
    return (2.0/(3*slope))*(max(phi,0.0)**1.5 - max(phi-slope*d,0.0)**1.5)

def log10_wkb(layers, voltage, mass_ratio=MASS_RATIO):
    # WKB exponent 2 * integral sqrt(2*m*U)/hbar dx; log form avoids underflow.
    v0 = 0.0
    action = 0.0
    for L, F in zip(layers, fields(layers, voltage)):
        action += integral_sqrt_barrier(L["phi"]-v0, F, L["d"])
        v0 += F*L["d"]
    coeff = 2*np.sqrt(2*mass_ratio*m_e*e)*1e-9/hbar
    return -coeff*action/np.log(10)

d_hf = EOT_TARGET*K_HFO2/K_SIO2
d_hf_redesign = (EOT_TARGET-1)*K_HFO2/K_SIO2
structures = {
    "SiO2 reference": [layer("SiO2",4,K_SIO2,PHI_SIO2)],
    "HfO2, matched EOT": [layer("HfO2",d_hf,K_HFO2,PHI_HFO2)],
    "HfO2 + 1 nm SiO2": [layer("SiO2",1,K_SIO2,PHI_SIO2),layer("HfO2",d_hf,K_HFO2,PHI_HFO2)],
    "Redesigned bilayer": [layer("SiO2",1,K_SIO2,PHI_SIO2),layer("HfO2",d_hf_redesign,K_HFO2,PHI_HFO2)],
}

def validate():
    assert np.isclose(d_hf, 35.8974358974359)
    assert np.isclose(eot(structures["HfO2, matched EOT"]),4)
    assert np.isclose(eot(structures["HfO2 + 1 nm SiO2"]),5)
    assert np.isclose(eot(structures["Redesigned bilayer"]),4)
    cap_ref=capacitance(structures["SiO2 reference"])
    assert np.isclose(capacitance(structures["HfO2, matched EOT"])/cap_ref,1)
    assert np.isclose(capacitance(structures["Redesigned bilayer"])/cap_ref,1)
    assert np.isclose(capacitance(structures["HfO2 + 1 nm SiO2"])/cap_ref,.8)
    for L in structures.values():
        F=fields(L,V_REF)
        assert np.isclose(sum(F[i]*x["d"] for i,x in enumerate(L)),V_REF)
        D = np.array([F[i]*x["k"] for i,x in enumerate(L)])
        assert np.allclose(D,D[0])
        assert log10_wkb(L,0)<0
        assert log10_wkb(L,2)>=log10_wkb(L,1)
    # Check closed-form integral against numerical quadrature.
    from scipy.integrate import quad
    for phi,s,d in ((3.5,.4,4),(1.5,.1,30),(1.5,0,20)):
        numerical=quad(lambda x: math.sqrt(max(phi-s*x,0)),0,d,points=([phi/s] if s and 0<phi/s<d else None))[0]
        assert np.isclose(integral_sqrt_barrier(phi,s,d),numerical,rtol=1e-9)
    print("All verification checks passed.")

def save(fig,name):
    fig.savefig(FIG/name,dpi=180,bbox_inches="tight")
    plt.close(fig)

def run():
    validate()
    plt.rcParams.update({"font.size":11,"axes.spines.top":False,"axes.spines.right":False,
        "axes.grid":True,"grid.alpha":.18,"figure.facecolor":"white"})
    colors=["#264b74","#008a84","#c47d27","#855ca2"]
    with (RES/"structure_comparison.csv").open("w",newline="") as f:
        writer=csv.writer(f)
        writer.writerow(["structure","total_nm","eot_nm","C_per_area_F_m2","C_at_1um2_fF","log10_WKB_at_1p6V"])
        for name,L in structures.items():
            C=capacitance(L)
            row=[name,sum(x["d"] for x in L),eot(L),C,C*1000,log10_wkb(L,V_REF)]
            writer.writerow(row)
            print(f"{name:25s} thickness {row[1]:6.2f} nm  EOT {row[2]:.2f} nm  C/A {C:.5f} F/m²")
    # Figure 1: material substitution and interface penalty.
    thickness=np.linspace(0.1,45,300)
    fig,ax=plt.subplots(figsize=(8,4.6))
    ax.plot(thickness,thickness*K_SIO2/K_HFO2,color=colors[1],lw=2,label="HfO2 alone")
    ax.plot(thickness,1+thickness*K_SIO2/K_HFO2,color=colors[2],lw=2,label="HfO2 + 1 nm SiO2")
    ax.axhline(4,ls="--",color="black",alpha=.7,label="Target EOT = 4 nm")
    for x,y,c in [(d_hf,4,colors[1]),(d_hf,5,colors[2]),(d_hf_redesign,4,colors[3])]:
        ax.scatter(x,y,color=c,s=48,zorder=4)
    ax.annotate("35.90 nm → 5 nm EOT",(d_hf,5),xytext=(17,5.75),arrowprops={"arrowstyle":"->","color":colors[2]},color=colors[2])
    ax.annotate("26.92 nm retains 4 nm EOT",(d_hf_redesign,4),xytext=(8,2.2),arrowprops={"arrowstyle":"->","color":colors[3]},color=colors[3])
    ax.set(xlabel="HfO2 physical thickness (nm)",ylabel="Equivalent oxide thickness (nm)",ylim=(0,6.6),title="Capacitance equivalence and interfacial oxide penalty")
    ax.legend(loc="upper left",frameon=False)
    save(fig,"01_eot.png")
    # Figure 2: equal-capacitance barriers at the same applied voltage.
    fig,axs=plt.subplots(1,3,figsize=(11,3.8),sharey=True)
    for ax,key,c in zip(axs,["SiO2 reference","HfO2, matched EOT","Redesigned bilayer"],[colors[0],colors[1],colors[3]]):
        for x,U in profiles(structures[key],V_REF):
            ax.plot(x,U,lw=2.2,color=c)
            ax.fill_between(x,0,np.maximum(U,0),alpha=.18,color=c)
        ax.axhline(0,color="black",ls="--",lw=1)
        if key=="Redesigned bilayer": ax.axvline(1,color="gray",ls=":",lw=1)
        ax.set(title=key,xlabel="Distance (nm)")
    axs[0].set_ylabel("Barrier energy relative to electron (eV)")
    fig.suptitle("Ideal barrier profiles, EOT = 4 nm and applied voltage = 1.6 V",fontweight="bold")
    fig.tight_layout()
    save(fig,"02_barrier_profiles.png")
    # Figure 3: transmission estimate, not current density.
    voltage=np.linspace(0,3,151)
    fig, ax=plt.subplots(figsize=(8,4.6))
    all_values=[]
    for (name,L),c in zip(structures.items(),colors):
        vals=np.array([log10_wkb(L,v) for v in voltage])
        all_values.append(vals)
        ax.plot(voltage,vals,label=name,color=c,lw=2)
    ax.axvline(V_REF,ls=":",color="#666666")
    ax.set(xlabel="Applied voltage across ideal dielectric (V)",ylabel="log10(WKB transmission estimate)",title="Illustrative tunnelling trend at a common effective mass")
    ax.legend(frameon=False,loc="best")
    save(fig,"03_tunnelling_trend.png")
    with (RES/"voltage_sweep.csv").open("w",newline="") as f:
        writer=csv.writer(f);writer.writerow(["voltage_V"]+list(structures))
        for v,*vals in zip(voltage,*all_values):writer.writerow([v,*vals])
    # Figure 4: equal-EOT comparison of capacitance and thickness.
    fig,ax=plt.subplots(1,2,figsize=(9,4))
    labels=["SiO2","HfO2","HfO2 + IL","Redesign"]
    bars=ax[0].bar(labels,[sum(x["d"] for x in L) for L in structures.values()],color=colors)
    ax[0].bar_label(bars,fmt="%.1f",padding=3)
    ax[0].set(ylabel="Total dielectric thickness (nm)",ylim=(0,42),title="Physical thickness")
    bars=ax[1].bar(labels,[capacitance(L)*1000 for L in structures.values()],color=colors)
    ax[1].bar_label(bars,fmt="%.2f",padding=3)
    ax[1].set(ylabel="Capacitance for 1 µm² (fF)",ylim=(0,11),title="Capacitance")
    for a in ax:a.tick_params(axis='x',labelrotation=15)
    fig.tight_layout()
    save(fig,"04_comparison.png")
if __name__=="__main__":
    run()
