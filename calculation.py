import os
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.gSystem.Load("/home/azhen/MG5_aMC_v3_8_1/Delphes/libDelphes.so")
ROOT.gInterpreter.Declare('#include "Math/Vector4D.h"')

file_path = "psi_pair/Events/run_01/tag_1_delphes_events.root"
df = ROOT.RDataFrame("Delphes", file_path)

# Lepton filtering
df = (df.Alias("el_pt", "Electron.PT").Alias("el_eta", "Electron.Eta")
    .Alias("el_phi", "Electron.Phi").Alias("el_q", "Electron.Charge")
    .Alias("mu_pt", "Muon.PT").Alias("mu_eta", "Muon.Eta")
    .Alias("mu_phi", "Muon.Phi").Alias("mu_q", "Muon.Charge")
    .Define("lep_pt",  "ROOT::VecOps::Concatenate(el_pt, mu_pt)")
    .Define("lep_eta", "ROOT::VecOps::Concatenate(el_eta, mu_eta)")
    .Define("lep_phi", "ROOT::VecOps::Concatenate(el_phi, mu_phi)")
    .Define("lep_q",   "ROOT::VecOps::Concatenate(el_q, mu_q)")
    # Basic lepton pT and pseudorapidity cuts
    .Define("good_lep", "lep_pt > 25.0 && abs(lep_eta) < 2.5")
    # Negative lepton filtering
    .Define("is_neg",  "good_lep && lep_q == -1")
    .Define("neg_lep_pt",  "lep_pt[is_neg]")
    .Define("neg_lep_eta", "lep_eta[is_neg]")
    .Define("neg_lep_phi", "lep_phi[is_neg]")
    # Positive lepton filtering
    .Define("is_pos",  "good_lep && lep_q == 1")
    .Define("pos_lep_pt",  "lep_pt[is_pos]")
    .Define("pos_lep_eta", "lep_eta[is_pos]")
    .Define("pos_lep_phi", "lep_phi[is_pos]")
    .Filter("neg_lep_pt.size() >= 1 && pos_lep_pt.size() >= 1", ">=1 good l- and >=1 good l+"))

# Jet filtering
df = (df.Alias("jet_pt",   "Jet.PT")
    .Alias("jet_eta",  "Jet.Eta")
    .Alias("jet_phi",  "Jet.Phi")
    .Alias("jet_mass", "Jet.Mass")
    .Alias("jet_btag", "Jet.BTag")
    # Non-b-tagged + basic jet pT and pseudorapidity cuts
    .Define("light", "jet_btag == 0 && jet_pt > 30.0 && abs(jet_eta) < 2.5")
    .Define("light_jet_pt",   "jet_pt[light]")
    .Define("light_jet_eta",  "jet_eta[light]")
    .Define("light_jet_phi",  "jet_phi[light]")
    .Define("light_jet_mass", "jet_mass[light]")
    .Filter("light_jet_pt.size() >= 6", ">=6 good non-b jets"))

df = df.Define("inv_mass", """
int n = ROOT::VecOps::ArgMax(neg_lep_pt);
int p = ROOT::VecOps::ArgMax(pos_lep_pt);

// Convert leptons and leading jets to (Px, Py, Pz, E)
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

                        double x = c12 + std::pow((m_psi1 - m_psi2) / 120.0, 2);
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
""")

os.makedirs("output", exist_ok=True)

canvas = ROOT.TCanvas("canvas", "canvas", 800, 600)
hist = df.Histo1D(
    ("inv_mass", "Reconstructed psi-- Invariant Mass;Mass [GeV];Events", 100, 0.0, 3000.0),
    "inv_mass"
)
hist.Draw()
canvas.SaveAs("output/inv_mass.png")