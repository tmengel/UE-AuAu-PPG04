#ifdef __CLING__
#pragma cling optimize(0)
#endif
void h2_towerbackground_vs_x_cent8()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:33:24 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-0.016,-4.9375,0.09066666,1.3125);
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
   Double_t xAxis72[201] = {0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.1, 0.11, 0.12, 0.13, 0.14, 0.15, 0.16, 0.17, 0.18, 0.19, 0.2, 0.21, 0.22, 0.23, 0.24, 0.25, 0.26, 0.27, 0.28, 0.29, 0.3, 0.31, 0.32, 0.33, 0.34, 0.35, 0.36, 0.37, 0.38, 0.39, 0.4, 0.41, 0.42, 0.43, 0.44, 0.45, 0.46, 0.47, 0.48, 0.49, 0.5, 0.51, 0.52, 0.53, 0.54, 0.55, 0.56, 0.57, 0.58, 0.59, 0.6, 0.61, 0.62, 0.63, 0.64, 0.65, 0.66, 0.67, 0.68, 0.69, 0.7, 0.71, 0.72, 0.73, 0.74, 0.75, 0.76, 0.77, 0.78, 0.79, 0.8, 0.81, 0.82, 0.83, 0.84, 0.85, 0.86, 0.87, 0.88, 0.89, 0.9, 0.91, 0.92, 0.93, 0.94, 0.95, 0.96, 0.97, 0.98, 0.99, 1, 1.01, 1.02, 1.03, 1.04, 1.05, 1.06, 1.07, 1.08, 1.09, 1.1, 1.11, 1.12, 1.13, 1.14, 1.15, 1.16, 1.17, 1.18, 1.19, 1.2, 1.21, 1.22, 1.23, 1.24, 1.25, 1.26, 1.27, 1.28, 1.29, 1.3, 1.31, 1.32, 1.33, 1.34, 1.35, 1.36, 1.37, 1.38, 1.39, 1.4, 1.41, 1.42, 1.43, 1.44, 1.45, 1.46, 1.47, 1.48, 1.49, 1.5, 1.51, 1.52, 1.53, 1.54, 1.55, 1.56, 1.57, 1.58, 1.59, 1.6, 1.61, 1.62, 1.63, 1.64, 1.65, 1.66, 1.67, 1.68, 1.69, 1.7, 1.71, 1.72, 1.73, 1.74, 1.75, 1.76, 1.77, 1.78, 1.79, 1.8, 1.81, 1.82, 1.83, 1.84, 1.85, 1.86, 1.87, 1.88, 1.89, 1.9, 1.91, 1.92, 1.93, 1.94, 1.95, 1.96, 1.97, 1.98, 1.99, 2}; 
   
   TH1D *h1_h2_towerbackground_vs_x_8__56 = new TH1D("h1_h2_towerbackground_vs_x_8__56","h2_towerbackground_vs_x",200, xAxis72);
   h1_h2_towerbackground_vs_x_8__56->SetBinContent(0,0.004356943);
   h1_h2_towerbackground_vs_x_8__56->SetBinContent(1,0.1323966);
   h1_h2_towerbackground_vs_x_8__56->SetBinContent(2,0.3605098);
   h1_h2_towerbackground_vs_x_8__56->SetBinContent(3,0.3050223);
   h1_h2_towerbackground_vs_x_8__56->SetBinContent(4,0.1409289);
   h1_h2_towerbackground_vs_x_8__56->SetBinContent(5,0.04631067);
   h1_h2_towerbackground_vs_x_8__56->SetBinContent(6,0.01200882);
   h1_h2_towerbackground_vs_x_8__56->SetBinContent(7,0.002414472);
   h1_h2_towerbackground_vs_x_8__56->SetBinContent(8,0.0003630785);
   h1_h2_towerbackground_vs_x_8__56->SetBinContent(9,2.723089e-05);
   h1_h2_towerbackground_vs_x_8__56->SetBinContent(10,1.815393e-05);
   h1_h2_towerbackground_vs_x_8__56->SetBinError(0,0.0001988663);
   h1_h2_towerbackground_vs_x_8__56->SetBinError(1,0.001096248);
   h1_h2_towerbackground_vs_x_8__56->SetBinError(2,0.001808959);
   h1_h2_towerbackground_vs_x_8__56->SetBinError(3,0.001663934);
   h1_h2_towerbackground_vs_x_8__56->SetBinError(4,0.00113102);
   h1_h2_towerbackground_vs_x_8__56->SetBinError(5,0.0006483519);
   h1_h2_towerbackground_vs_x_8__56->SetBinError(6,0.000330157);
   h1_h2_towerbackground_vs_x_8__56->SetBinError(7,0.0001480408);
   h1_h2_towerbackground_vs_x_8__56->SetBinError(8,5.740776e-05);
   h1_h2_towerbackground_vs_x_8__56->SetBinError(9,1.572176e-05);
   h1_h2_towerbackground_vs_x_8__56->SetBinError(10,1.283676e-05);
   h1_h2_towerbackground_vs_x_8__56->SetMinimum(0.0001);
   h1_h2_towerbackground_vs_x_8__56->SetMaximum(10);
   h1_h2_towerbackground_vs_x_8__56->SetEntries(110169);
   h1_h2_towerbackground_vs_x_8__56->SetStats(0);
   h1_h2_towerbackground_vs_x_8__56->SetLineWidth(2);
   h1_h2_towerbackground_vs_x_8__56->SetMarkerStyle(20);
   h1_h2_towerbackground_vs_x_8__56->SetMarkerSize(1.2);
   h1_h2_towerbackground_vs_x_8__56->GetXaxis()->SetTitle("E_{T}^{Bkgd}(#eta, #phi) [GeV]");
   h1_h2_towerbackground_vs_x_8__56->GetXaxis()->SetRange(1,8);
   h1_h2_towerbackground_vs_x_8__56->GetXaxis()->SetNdivisions(505);
   h1_h2_towerbackground_vs_x_8__56->GetXaxis()->SetLabelFont(42);
   h1_h2_towerbackground_vs_x_8__56->GetXaxis()->SetLabelSize(0.05);
   h1_h2_towerbackground_vs_x_8__56->GetXaxis()->SetTitleSize(0.05);
   h1_h2_towerbackground_vs_x_8__56->GetXaxis()->SetTitleOffset(1.4);
   h1_h2_towerbackground_vs_x_8__56->GetXaxis()->SetTitleFont(42);
   h1_h2_towerbackground_vs_x_8__56->GetYaxis()->SetTitle("Probability Density [a.u.]");
   h1_h2_towerbackground_vs_x_8__56->GetYaxis()->SetLabelFont(42);
   h1_h2_towerbackground_vs_x_8__56->GetYaxis()->SetLabelSize(0.05);
   h1_h2_towerbackground_vs_x_8__56->GetYaxis()->SetTitleSize(0.05);
   h1_h2_towerbackground_vs_x_8__56->GetYaxis()->SetTitleOffset(1.4);
   h1_h2_towerbackground_vs_x_8__56->GetYaxis()->SetTitleFont(42);
   h1_h2_towerbackground_vs_x_8__56->GetZaxis()->SetLabelFont(42);
   h1_h2_towerbackground_vs_x_8__56->GetZaxis()->SetLabelSize(0.05);
   h1_h2_towerbackground_vs_x_8__56->GetZaxis()->SetTitleSize(0.05);
   h1_h2_towerbackground_vs_x_8__56->GetZaxis()->SetTitleOffset(1);
   h1_h2_towerbackground_vs_x_8__56->GetZaxis()->SetTitleFont(42);
   h1_h2_towerbackground_vs_x_8__56->Draw("P");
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
