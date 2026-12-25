from pathlib import Path
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.gSystem.Load("/home/azhen/MG5_aMC_v3_8_1/Delphes/libDelphes.so")

# 1. Mass-agnostic chi2 reconstruction (compiled once for all 10 mass points)
ROOT.gInterpreter.Declare(r"""
#include "Math/Vector4D.h"
#include "ROOT/RVec.hxx"
#include <algorithm>
#include <cmath>
#include <vector>

double reco_psi_mass(
    const ROOT::RVec<float>& neg_lep_pt, const ROOT::RVec<float>& neg_lep_eta, const ROOT::RVec<float>& neg_lep_phi,
    const ROOT::RVec<float>& pos_lep_pt, const ROOT::RVec<float>& pos_lep_eta, const ROOT::RVec<float>& pos_lep_phi,
    const ROOT::RVec<float>& light_jet_pt, const ROOT::RVec<float>& light_jet_eta,
    const ROOT::RVec<float>& light_jet_phi, const ROOT::RVec<float>& light_jet_mass)
{
    int n = ROOT::VecOps::ArgMax(neg_lep_pt);
    int p = ROOT::VecOps::ArgMax(pos_lep_pt);

    auto ln = ROOT::Math::PxPyPzEVector(
        ROOT::Math::PtEtaPhiMVector(neg_lep_pt[n], neg_lep_eta[n], neg_lep_phi[n], 0.0));
    auto lp = ROOT::Math::PxPyPzEVector(
        ROOT::Math::PtEtaPhiMVector(pos_lep_pt[p], pos_lep_eta[p], pos_lep_phi[p], 0.0));

    int nj = std::min<int>(light_jet_pt.size(), 8);
    std::vector<ROOT::Math::PxPyPzEVector> jets;
    jets.reserve(nj);
    for (int i = 0; i < nj; ++i) {
        jets.emplace_back(
            ROOT::Math::PtEtaPhiMVector(light_jet_pt[i], light_jet_eta[i], light_jet_phi[i], light_jet_mass[i]));
    }

    double chi2 = 1e9;
    double mass = 0.0;

    for (int w11 = 0; w11 + 1 < nj; ++w11) {
        for (int w12 = w11 + 1; w12 < nj; ++w12) {
            auto W1 = jets[w11] + jets[w12];
            double c1 = std::pow((W1.M() - 80.379) / 12.0, 2);
            if (c1 >= chi2) continue;

            for (int w21 = 0; w21 + 1 < nj; ++w21) {
                if (w21 == w11 || w21 == w12) continue;
                for (int w22 = w21 + 1; w22 < nj; ++w22) {
                    if (w22 == w11 || w22 == w12) continue;
                    auto W2 = jets[w21] + jets[w22];
                    double c12 = c1 + std::pow((W2.M() - 80.379) / 12.0, 2);
                    if (c12 >= chi2) continue;

                    for (int g1 = 0; g1 < nj; ++g1) {
                        if (g1 == w11 || g1 == w12 || g1 == w21 || g1 == w22) continue;
                        double m_psi1 = (W1 + jets[g1] + ln).M();

                        for (int g2 = 0; g2 < nj; ++g2) {
                            if (g2 == g1 || g2 == w11 || g2 == w12 || g2 == w21 || g2 == w22) continue;
                            double m_psi2 = (W2 + jets[g2] + lp).M();

                            double m_avg = 0.5 * (m_psi1 + m_psi2);
                            double sigma_dm = std::max(40.0, 0.08 * m_avg);

                            double x = c12 + std::pow((m_psi1 - m_psi2) / sigma_dm, 2);
                            if (x < chi2) {
                                chi2 = x;
                                mass = m_psi1;
                            }
                        }
                    }
                }
            }
        }
    }
    return mass;
}
""")

# 2. Input / output folders
EVENTS_DIR = Path("/home/azhen/projects/psi--lgw/psi_pair_scan/Events")
OUTPUT_DIR = Path("output")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# 3. Loop over 500, 1000, ..., 5000 GeV and save one plot per mass
for mass_gev in range(500, 5001, 500):
    file_path = EVENTS_DIR / f"psi_{mass_gev}" / "tag_1_delphes_events.root"
    if not file_path.exists():
        print(f"Skipping {mass_gev} GeV (not found: {file_path})")
        continue

    df = ROOT.RDataFrame("Delphes", str(file_path))

    # Lepton selection: pT > 25 GeV, |eta| < 2.5, at least one l- and one l+
    df = (df
        .Alias("el_pt", "Electron.PT").Alias("el_eta", "Electron.Eta")
        .Alias("el_phi", "Electron.Phi").Alias("el_q", "Electron.Charge")
        .Alias("mu_pt", "Muon.PT").Alias("mu_eta", "Muon.Eta")
        .Alias("mu_phi", "Muon.Phi").Alias("mu_q", "Muon.Charge")
        .Define("lep_pt",  "ROOT::VecOps::Concatenate(el_pt, mu_pt)")
        .Define("lep_eta", "ROOT::VecOps::Concatenate(el_eta, mu_eta)")
        .Define("lep_phi", "ROOT::VecOps::Concatenate(el_phi, mu_phi)")
        .Define("lep_q",   "ROOT::VecOps::Concatenate(el_q, mu_q)")
        .Define("good_lep", "lep_pt > 25.0 && abs(lep_eta) < 2.5")
        .Define("is_neg",  "good_lep && lep_q == -1")
        .Define("neg_lep_pt",  "lep_pt[is_neg]")
        .Define("neg_lep_eta", "lep_eta[is_neg]")
        .Define("neg_lep_phi", "lep_phi[is_neg]")
        .Define("is_pos",  "good_lep && lep_q == 1")
        .Define("pos_lep_pt",  "lep_pt[is_pos]")
        .Define("pos_lep_eta", "lep_eta[is_pos]")
        .Define("pos_lep_phi", "lep_phi[is_pos]")
        .Filter("neg_lep_pt.size() >= 1 && pos_lep_pt.size() >= 1"))

    # Jet selection: non-b-tagged, pT > 30 GeV, |eta| < 2.5, at least 6 jets
    df = (df
        .Alias("jet_pt",   "Jet.PT")
        .Alias("jet_eta",  "Jet.Eta")
        .Alias("jet_phi",  "Jet.Phi")
        .Alias("jet_mass", "Jet.Mass")
        .Alias("jet_btag", "Jet.BTag")
        .Define("light", "jet_btag == 0 && jet_pt > 30.0 && abs(jet_eta) < 2.5")
        .Define("light_jet_pt",   "jet_pt[light]")
        .Define("light_jet_eta",  "jet_eta[light]")
        .Define("light_jet_phi",  "jet_phi[light]")
        .Define("light_jet_mass", "jet_mass[light]")
        .Filter("light_jet_pt.size() >= 6")
        .Define(
            "inv_mass",
            "reco_psi_mass(neg_lep_pt, neg_lep_eta, neg_lep_phi, "
            "pos_lep_pt, pos_lep_eta, pos_lep_phi, "
            "light_jet_pt, light_jet_eta, light_jet_phi, light_jet_mass)"
        ))

    hist_ptr = df.Histo1D(
        (f"inv_mass_{mass_gev}", f"Reconstructed #psi^{{--}} Mass ({mass_gev} GeV);Mass [GeV];Events",
         100, 0.0, mass_gev * 1.5),
        "inv_mass"
    )

    h = hist_ptr.GetValue()
    canvas = ROOT.TCanvas(f"c_{mass_gev}", f"c_{mass_gev}", 800, 600)
    h.SetLineWidth(2)
    h.Draw("HIST")
    canvas.SaveAs(str(OUTPUT_DIR / f"inv_mass_{mass_gev}GeV.png"))
    print(f"Saved output/inv_mass_{mass_gev}GeV.png")