#ifdef __CLING__
#pragma cling optimize(0)
#endif
void g_sigma_vs_towerarea_ratio_2()
{
//=========Macro generated from canvas: c2/c2
//=========  (Fri Jan  1 04:33:49 2027) by ROOT version 6.32.06
   TCanvas *c2 = new TCanvas("c2", "c2",1,1,800,576);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c2->Range(-50.10633,0.7849019,263.0582,1.066805);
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
   
   Double_t g_sigma_vs_towerarea_ratio_fx1059[9] = { 1, 4, 12, 30, 56, 90, 132, 169, 225 };
   Double_t g_sigma_vs_towerarea_ratio_fy1059[9] = { 1, 0.9974421, 1.002272, 1.018783, 1.031189, 1.030875, 1.015016, 0.9828206, 0.8557345 };
   Double_t g_sigma_vs_towerarea_ratio_fex1059[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_vs_towerarea_ratio_fey1059[9] = { 0.0001096502, 0.0002569095, 0.0005498424, 0.001168489, 0.002080505, 0.003275843, 0.00460557, 0.005651964, 0.007169541 };
   TGraphErrors *gre = new TGraphErrors(9,g_sigma_vs_towerarea_ratio_fx1059,g_sigma_vs_towerarea_ratio_fy1059,g_sigma_vs_towerarea_ratio_fex1059,g_sigma_vs_towerarea_ratio_fey1059);
   gre->SetName("g_sigma_vs_towerarea_ratio");
   gre->SetTitle("Graph");
   gre->SetFillStyle(1000);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_sigma_vs_towerarea_ratio1059 = new TH1F("Graph_g_sigma_vs_towerarea_ratio1059","Graph",100,0,247.4);
   Graph_g_sigma_vs_towerarea_ratio1059->SetMinimum(0.8300064);
   Graph_g_sigma_vs_towerarea_ratio1059->SetMaximum(1.05271);
   Graph_g_sigma_vs_towerarea_ratio1059->SetDirectory(nullptr);
   Graph_g_sigma_vs_towerarea_ratio1059->SetStats(0);
   Graph_g_sigma_vs_towerarea_ratio1059->SetLineWidth(2);
   Graph_g_sigma_vs_towerarea_ratio1059->SetMarkerStyle(20);
   Graph_g_sigma_vs_towerarea_ratio1059->SetMarkerSize(1.2);
   Graph_g_sigma_vs_towerarea_ratio1059->GetXaxis()->SetTitle("A^{window} / A^{1 #times 1} ");
   Graph_g_sigma_vs_towerarea_ratio1059->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_vs_towerarea_ratio1059->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_vs_towerarea_ratio1059->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1059->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1059->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_vs_towerarea_ratio1059->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_vs_towerarea_ratio1059->GetYaxis()->SetTitle("#bar{#sigma} / Fit ");
   Graph_g_sigma_vs_towerarea_ratio1059->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_vs_towerarea_ratio1059->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1059->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1059->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_vs_towerarea_ratio1059->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_vs_towerarea_ratio1059->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_vs_towerarea_ratio1059->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1059->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1059->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_vs_towerarea_ratio1059->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_vs_towerarea_ratio1059);
   
   
   TF1 *f11060 = new TF1("f1","[0]*(x^[1])",0,250, TF1::EAddToList::kNo);
   f11060->SetFillColor(19);
   f11060->SetFillStyle(0);
   f11060->SetMarkerStyle(20);
   f11060->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   f11060->SetLineColor(ci);
   f11060->SetLineStyle(2);
   f11060->SetLineWidth(2);
   f11060->SetChisquare(37084.22);
   f11060->SetNDF(8);
   f11060->GetXaxis()->SetLabelFont(42);
   f11060->GetXaxis()->SetLabelSize(0.05);
   f11060->GetXaxis()->SetTitleSize(0.05);
   f11060->GetXaxis()->SetTitleOffset(1.4);
   f11060->GetXaxis()->SetTitleFont(42);
   f11060->GetYaxis()->SetLabelFont(42);
   f11060->GetYaxis()->SetLabelSize(0.05);
   f11060->GetYaxis()->SetTitleSize(0.05);
   f11060->GetYaxis()->SetTitleOffset(1.4);
   f11060->GetYaxis()->SetTitleFont(42);
   f11060->SetParameter(0,0.3840661);
   f11060->SetParError(0,0);
   f11060->SetParLimits(0,0.3840661,0.3840661);
   f11060->SetParameter(1,0.5702302);
   f11060->SetParError(1,5.256603e-05);
   f11060->SetParLimits(1,0,0);
   f11060->SetParent(gre);
   gre->GetListOfFunctions()->Add(f11060);
   gre->Draw("ap");
   c2->Modified();
   c2->SetSelected(c2);
}
