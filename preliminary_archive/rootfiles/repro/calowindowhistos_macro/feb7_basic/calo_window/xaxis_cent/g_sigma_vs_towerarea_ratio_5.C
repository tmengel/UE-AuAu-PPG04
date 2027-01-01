#ifdef __CLING__
#pragma cling optimize(0)
#endif
void g_sigma_vs_towerarea_ratio_5()
{
//=========Macro generated from canvas: c2/c2
//=========  (Fri Jan  1 04:44:35 2027) by ROOT version 6.32.06
   TCanvas *c2 = new TCanvas("c2", "c2",1,1,800,576);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c2->Range(-50.10633,0.7794254,263.0582,1.070549);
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
   
   Double_t g_sigma_vs_towerarea_ratio_fx1119[9] = { 1, 4, 12, 30, 56, 90, 132, 169, 225 };
   Double_t g_sigma_vs_towerarea_ratio_fy1119[9] = { 1, 1.014497, 1.025279, 1.035179, 1.035682, 1.023229, 0.9969397, 0.9612493, 0.8485866 };
   Double_t g_sigma_vs_towerarea_ratio_fex1119[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_vs_towerarea_ratio_fey1119[9] = { 7.992536e-05, 0.0001843666, 0.0003711781, 0.0007069792, 0.001144706, 0.001684044, 0.002272546, 0.002734579, 0.00341582 };
   TGraphErrors *gre = new TGraphErrors(9,g_sigma_vs_towerarea_ratio_fx1119,g_sigma_vs_towerarea_ratio_fy1119,g_sigma_vs_towerarea_ratio_fex1119,g_sigma_vs_towerarea_ratio_fey1119);
   gre->SetName("g_sigma_vs_towerarea_ratio");
   gre->SetTitle("Graph");
   gre->SetFillStyle(1000);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_sigma_vs_towerarea_ratio1119 = new TH1F("Graph_g_sigma_vs_towerarea_ratio1119","Graph",100,0,247.4);
   Graph_g_sigma_vs_towerarea_ratio1119->SetMinimum(0.8260051);
   Graph_g_sigma_vs_towerarea_ratio1119->SetMaximum(1.055993);
   Graph_g_sigma_vs_towerarea_ratio1119->SetDirectory(nullptr);
   Graph_g_sigma_vs_towerarea_ratio1119->SetStats(0);
   Graph_g_sigma_vs_towerarea_ratio1119->SetLineWidth(2);
   Graph_g_sigma_vs_towerarea_ratio1119->SetMarkerStyle(20);
   Graph_g_sigma_vs_towerarea_ratio1119->SetMarkerSize(1.2);
   Graph_g_sigma_vs_towerarea_ratio1119->GetXaxis()->SetTitle("A^{window} / A^{1 #times 1} ");
   Graph_g_sigma_vs_towerarea_ratio1119->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_vs_towerarea_ratio1119->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_vs_towerarea_ratio1119->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1119->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1119->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_vs_towerarea_ratio1119->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_vs_towerarea_ratio1119->GetYaxis()->SetTitle("#bar{#sigma} / Fit ");
   Graph_g_sigma_vs_towerarea_ratio1119->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_vs_towerarea_ratio1119->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1119->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1119->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_vs_towerarea_ratio1119->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_vs_towerarea_ratio1119->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_vs_towerarea_ratio1119->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1119->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1119->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_vs_towerarea_ratio1119->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_vs_towerarea_ratio1119);
   
   
   TF1 *f11120 = new TF1("f1","[0]*(x^[1])",0,250, TF1::EAddToList::kNo);
   f11120->SetFillColor(19);
   f11120->SetFillStyle(0);
   f11120->SetMarkerStyle(20);
   f11120->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   f11120->SetLineColor(ci);
   f11120->SetLineStyle(2);
   f11120->SetLineWidth(2);
   f11120->SetChisquare(44944.71);
   f11120->SetNDF(8);
   f11120->GetXaxis()->SetLabelFont(42);
   f11120->GetXaxis()->SetLabelSize(0.05);
   f11120->GetXaxis()->SetTitleSize(0.05);
   f11120->GetXaxis()->SetTitleOffset(1.4);
   f11120->GetXaxis()->SetTitleFont(42);
   f11120->GetYaxis()->SetLabelFont(42);
   f11120->GetYaxis()->SetLabelSize(0.05);
   f11120->GetYaxis()->SetTitleSize(0.05);
   f11120->GetYaxis()->SetTitleOffset(1.4);
   f11120->GetYaxis()->SetTitleFont(42);
   f11120->SetParameter(0,0.2073703);
   f11120->SetParError(0,0);
   f11120->SetParLimits(0,0.2073703,0.2073703);
   f11120->SetParameter(1,0.5419295);
   f11120->SetParError(1,5.965507e-05);
   f11120->SetParLimits(1,0,0);
   f11120->SetParent(gre);
   gre->GetListOfFunctions()->Add(f11120);
   gre->Draw("ap");
   c2->Modified();
   c2->SetSelected(c2);
}
