#ifdef __CLING__
#pragma cling optimize(0)
#endif
void g_sigma_vs_towerarea_ratio_4()
{
//=========Macro generated from canvas: c2/c2
//=========  (Fri Jan  1 04:44:35 2027) by ROOT version 6.32.06
   TCanvas *c2 = new TCanvas("c2", "c2",1,1,800,576);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c2->Range(-50.10633,0.7813778,263.0582,1.067925);
   c2->SetFillColor(0);
   c2->SetBorderMode(0);
   c2->SetBorderSize(2);
   c2->SetTickx(1);
   c2->SetTicky(1);
   c2->SetLeftMargin(0.16);
   c2->SetRightMargin(0.05);
   c2->SetTopMargin(0.05);
   c2->SetBottomMargin(0.16);
   c2->SetFrameBorderMode(0);
   c2->SetFrameBorderMode(0);
   
   Double_t g_sigma_vs_towerarea_ratio_fx1099[9] = { 1, 4, 12, 30, 56, 90, 132, 169, 225 };
   Double_t g_sigma_vs_towerarea_ratio_fy1099[9] = { 1, 1.008304, 1.016441, 1.028516, 1.033291, 1.025492, 1.003309, 0.9689387, 0.8505868 };
   Double_t g_sigma_vs_towerarea_ratio_fex1099[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_vs_towerarea_ratio_fey1099[9] = { 9.201107e-05, 0.0002128156, 0.0004364941, 0.0008615942, 0.001442913, 0.002175784, 0.002978278, 0.003604221, 0.004497017 };
   TGraphErrors *gre = new TGraphErrors(9,g_sigma_vs_towerarea_ratio_fx1099,g_sigma_vs_towerarea_ratio_fy1099,g_sigma_vs_towerarea_ratio_fex1099,g_sigma_vs_towerarea_ratio_fey1099);
   gre->SetName("g_sigma_vs_towerarea_ratio");
   gre->SetTitle("Graph");
   gre->SetFillStyle(1000);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_sigma_vs_towerarea_ratio1099 = new TH1F("Graph_g_sigma_vs_towerarea_ratio1099","Graph",100,0,247.4);
   Graph_g_sigma_vs_towerarea_ratio1099->SetMinimum(0.8272254);
   Graph_g_sigma_vs_towerarea_ratio1099->SetMaximum(1.053598);
   Graph_g_sigma_vs_towerarea_ratio1099->SetDirectory(nullptr);
   Graph_g_sigma_vs_towerarea_ratio1099->SetStats(0);
   Graph_g_sigma_vs_towerarea_ratio1099->SetLineWidth(2);
   Graph_g_sigma_vs_towerarea_ratio1099->SetMarkerStyle(20);
   Graph_g_sigma_vs_towerarea_ratio1099->SetMarkerSize(1.2);
   Graph_g_sigma_vs_towerarea_ratio1099->GetXaxis()->SetTitle("A^{window} / A^{1 #times 1} ");
   Graph_g_sigma_vs_towerarea_ratio1099->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_vs_towerarea_ratio1099->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_vs_towerarea_ratio1099->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1099->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1099->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_vs_towerarea_ratio1099->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_vs_towerarea_ratio1099->GetYaxis()->SetTitle("#bar{#sigma} / Fit ");
   Graph_g_sigma_vs_towerarea_ratio1099->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_vs_towerarea_ratio1099->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1099->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1099->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_vs_towerarea_ratio1099->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_vs_towerarea_ratio1099->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_vs_towerarea_ratio1099->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1099->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1099->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_vs_towerarea_ratio1099->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_vs_towerarea_ratio1099);
   
   
   TF1 *f11100 = new TF1("f1","[0]*(x^[1])",0,250, TF1::EAddToList::kNo);
   f11100->SetFillColor(19);
   f11100->SetFillStyle(0);
   f11100->SetMarkerStyle(20);
   f11100->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   f11100->SetLineColor(ci);
   f11100->SetLineStyle(2);
   f11100->SetLineWidth(2);
   f11100->SetChisquare(40187.64);
   f11100->SetNDF(8);
   f11100->GetXaxis()->SetLabelFont(42);
   f11100->GetXaxis()->SetLabelSize(0.05);
   f11100->GetXaxis()->SetTitleSize(0.05);
   f11100->GetXaxis()->SetTitleOffset(1.4);
   f11100->GetXaxis()->SetTitleFont(42);
   f11100->GetYaxis()->SetLabelFont(42);
   f11100->GetYaxis()->SetLabelSize(0.05);
   f11100->GetYaxis()->SetTitleSize(0.05);
   f11100->GetYaxis()->SetTitleOffset(1.4);
   f11100->GetYaxis()->SetTitleFont(42);
   f11100->SetParameter(0,0.2572334);
   f11100->SetParError(0,0);
   f11100->SetParLimits(0,0.2572334,0.2572334);
   f11100->SetParameter(1,0.5534216);
   f11100->SetParError(1,5.80989e-05);
   f11100->SetParLimits(1,0,0);
   f11100->SetParent(gre);
   gre->GetListOfFunctions()->Add(f11100);
   gre->Draw("ap");
   c2->Modified();
   c2->SetSelected(c2);
}
