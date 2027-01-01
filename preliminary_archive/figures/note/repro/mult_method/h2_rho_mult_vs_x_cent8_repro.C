#ifdef __CLING__
#pragma cling optimize(0)
#endif
void h2_rho_mult_vs_x_cent8()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:44:10 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-0.0009000001,-4.9375,0.0051,1.3125);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetLogy();
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   Double_t xAxis71[201] = {0, 0.0005, 0.001, 0.0015, 0.002, 0.0025, 0.003, 0.0035, 0.004, 0.0045, 0.005, 0.0055, 0.006, 0.0065, 0.007, 0.0075, 0.008, 0.0085, 0.009000001, 0.0095, 0.01, 0.0105, 0.011, 0.0115, 0.012, 0.0125, 0.013, 0.0135, 0.014, 0.0145, 0.015, 0.0155, 0.016, 0.0165, 0.017, 0.0175, 0.018, 0.0185, 0.019, 0.0195, 0.02, 0.0205, 0.021, 0.0215, 0.022, 0.0225, 0.023, 0.0235, 0.024, 0.0245, 0.025, 0.0255, 0.026, 0.0265, 0.027, 0.0275, 0.028, 0.0285, 0.029, 0.0295, 0.03, 0.0305, 0.031, 0.0315, 0.032, 0.0325, 0.033, 0.0335, 0.034, 0.0345, 0.035, 0.0355, 0.036, 0.0365, 0.037, 0.0375, 0.038, 0.0385, 0.039, 0.0395, 0.04, 0.0405, 0.041, 0.0415, 0.042, 0.0425, 0.043, 0.0435, 0.044, 0.0445, 0.045, 0.0455, 0.046, 0.0465, 0.047, 0.0475, 0.048, 0.0485, 0.049, 0.0495, 0.05, 0.0505, 0.051, 0.0515, 0.052, 0.0525, 0.053, 0.0535, 0.054, 0.0545, 0.055, 0.0555, 0.056, 0.0565, 0.057, 0.0575, 0.058, 0.0585, 0.059, 0.0595, 0.06, 0.0605, 0.061, 0.0615, 0.062, 0.0625, 0.063, 0.0635, 0.064, 0.0645, 0.065, 0.0655, 0.066, 0.0665, 0.067, 0.0675, 0.068, 0.0685, 0.069, 0.0695, 0.07, 0.0705, 0.071, 0.0715, 0.072, 0.0725, 0.073, 0.0735, 0.074, 0.0745, 0.075, 0.0755, 0.076, 0.0765, 0.077, 0.0775, 0.078, 0.0785, 0.079, 0.0795, 0.08, 0.0805, 0.081, 0.08150001, 0.08199999, 0.0825, 0.083, 0.08350001, 0.08400001, 0.0845, 0.085, 0.0855, 0.086, 0.0865, 0.087, 0.0875, 0.088, 0.0885, 0.08900001, 0.0895, 0.09, 0.0905, 0.09100001, 0.09150001, 0.092, 0.0925, 0.093, 0.0935, 0.094, 0.0945, 0.095, 0.0955, 0.096, 0.09650001, 0.097, 0.0975, 0.098, 0.09850001, 0.09900001, 0.0995, 0.1}; 
   
   TH1D *h1_h2_rho_mult_vs_x_8__55 = new TH1D("h1_h2_rho_mult_vs_x_8__55","h2_rho_mult_vs_x",200, xAxis71);
   h1_h2_rho_mult_vs_x_8__55->SetBinContent(1,0.0005540364);
   h1_h2_rho_mult_vs_x_8__55->SetBinContent(2,0.175147);
   h1_h2_rho_mult_vs_x_8__55->SetBinContent(3,0.4593856);
   h1_h2_rho_mult_vs_x_8__55->SetBinContent(4,0.2390667);
   h1_h2_rho_mult_vs_x_8__55->SetBinContent(5,0.08444587);
   h1_h2_rho_mult_vs_x_8__55->SetBinContent(6,0.02884564);
   h1_h2_rho_mult_vs_x_8__55->SetBinContent(7,0.009061176);
   h1_h2_rho_mult_vs_x_8__55->SetBinContent(8,0.002662949);
   h1_h2_rho_mult_vs_x_8__55->SetBinContent(9,0.0006702054);
   h1_h2_rho_mult_vs_x_8__55->SetBinContent(10,8.042464e-05);
   h1_h2_rho_mult_vs_x_8__55->SetBinContent(11,6.25525e-05);
   h1_h2_rho_mult_vs_x_8__55->SetBinContent(12,1.787214e-05);
   h1_h2_rho_mult_vs_x_8__55->SetBinError(1,7.03627e-05);
   h1_h2_rho_mult_vs_x_8__55->SetBinError(2,0.00125105);
   h1_h2_rho_mult_vs_x_8__55->SetBinError(3,0.002026105);
   h1_h2_rho_mult_vs_x_8__55->SetBinError(4,0.001461615);
   h1_h2_rho_mult_vs_x_8__55->SetBinError(5,0.0008686854);
   h1_h2_rho_mult_vs_x_8__55->SetBinError(6,0.0005077073);
   h1_h2_rho_mult_vs_x_8__55->SetBinError(7,0.0002845546);
   h1_h2_rho_mult_vs_x_8__55->SetBinError(8,0.0001542605);
   h1_h2_rho_mult_vs_x_8__55->SetBinError(9,7.738865e-05);
   h1_h2_rho_mult_vs_x_8__55->SetBinError(10,2.680821e-05);
   h1_h2_rho_mult_vs_x_8__55->SetBinError(11,2.364262e-05);
   h1_h2_rho_mult_vs_x_8__55->SetBinError(12,1.263751e-05);
   h1_h2_rho_mult_vs_x_8__55->SetMinimum(0.0001);
   h1_h2_rho_mult_vs_x_8__55->SetMaximum(10);
   h1_h2_rho_mult_vs_x_8__55->SetEntries(111906);
   h1_h2_rho_mult_vs_x_8__55->SetStats(0);
   h1_h2_rho_mult_vs_x_8__55->SetLineWidth(2);
   h1_h2_rho_mult_vs_x_8__55->SetMarkerStyle(20);
   h1_h2_rho_mult_vs_x_8__55->SetMarkerSize(1.2);
   h1_h2_rho_mult_vs_x_8__55->GetXaxis()->SetTitle("#rho_{M} [GeV]");
   h1_h2_rho_mult_vs_x_8__55->GetXaxis()->SetRange(1,9);
   h1_h2_rho_mult_vs_x_8__55->GetXaxis()->SetNdivisions(505);
   h1_h2_rho_mult_vs_x_8__55->GetXaxis()->SetLabelFont(42);
   h1_h2_rho_mult_vs_x_8__55->GetXaxis()->SetLabelSize(0.05);
   h1_h2_rho_mult_vs_x_8__55->GetXaxis()->SetTitleSize(0.05);
   h1_h2_rho_mult_vs_x_8__55->GetXaxis()->SetTitleOffset(1.4);
   h1_h2_rho_mult_vs_x_8__55->GetXaxis()->SetTitleFont(42);
   h1_h2_rho_mult_vs_x_8__55->GetYaxis()->SetTitle("Probability Density [a.u.]");
   h1_h2_rho_mult_vs_x_8__55->GetYaxis()->SetLabelFont(42);
   h1_h2_rho_mult_vs_x_8__55->GetYaxis()->SetLabelSize(0.05);
   h1_h2_rho_mult_vs_x_8__55->GetYaxis()->SetTitleSize(0.05);
   h1_h2_rho_mult_vs_x_8__55->GetYaxis()->SetTitleOffset(1.4);
   h1_h2_rho_mult_vs_x_8__55->GetYaxis()->SetTitleFont(42);
   h1_h2_rho_mult_vs_x_8__55->GetZaxis()->SetLabelFont(42);
   h1_h2_rho_mult_vs_x_8__55->GetZaxis()->SetLabelSize(0.05);
   h1_h2_rho_mult_vs_x_8__55->GetZaxis()->SetTitleSize(0.05);
   h1_h2_rho_mult_vs_x_8__55->GetZaxis()->SetTitleOffset(1);
   h1_h2_rho_mult_vs_x_8__55->GetZaxis()->SetTitleFont(42);
   h1_h2_rho_mult_vs_x_8__55->Draw("P");
   TLatex *   tex = new TLatex(0.19,0.85,"#it{#bf{sPHENIX}} Internal");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.8,"2024 Au+Au 200 GeV");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.75,"80-0 %");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
