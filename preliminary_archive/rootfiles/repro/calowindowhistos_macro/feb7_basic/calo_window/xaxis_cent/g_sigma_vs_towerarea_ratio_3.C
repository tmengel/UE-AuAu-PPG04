#ifdef __CLING__
#pragma cling optimize(0)
#endif
void g_sigma_vs_towerarea_ratio_3()
{
//=========Macro generated from canvas: c2/c2
//=========  (Fri Jan  1 04:44:35 2027) by ROOT version 6.32.06
   TCanvas *c2 = new TCanvas("c2", "c2",1,1,800,576);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c2->Range(-50.10633,0.7843133,263.0582,1.066246);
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
   
   Double_t g_sigma_vs_towerarea_ratio_fx1079[9] = { 1, 4, 12, 30, 56, 90, 132, 169, 225 };
   Double_t g_sigma_vs_towerarea_ratio_fy1079[9] = { 1, 1.001524, 1.00745, 1.022249, 1.031818, 1.028708, 1.010455, 0.9774871, 0.8538118 };
   Double_t g_sigma_vs_towerarea_ratio_fex1079[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_vs_towerarea_ratio_fey1079[9] = { 0.0001019563, 0.000237495, 0.0004979519, 0.001022051, 0.001770977, 0.002735919, 0.003799661, 0.004629632, 0.005828646 };
   TGraphErrors *gre = new TGraphErrors(9,g_sigma_vs_towerarea_ratio_fx1079,g_sigma_vs_towerarea_ratio_fy1079,g_sigma_vs_towerarea_ratio_fex1079,g_sigma_vs_towerarea_ratio_fey1079);
   gre->SetName("g_sigma_vs_towerarea_ratio");
   gre->SetTitle("Graph");
   gre->SetFillStyle(1000);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_sigma_vs_towerarea_ratio1079 = new TH1F("Graph_g_sigma_vs_towerarea_ratio1079","Graph",100,0,247.4);
   Graph_g_sigma_vs_towerarea_ratio1079->SetMinimum(0.8294225);
   Graph_g_sigma_vs_towerarea_ratio1079->SetMaximum(1.052149);
   Graph_g_sigma_vs_towerarea_ratio1079->SetDirectory(nullptr);
   Graph_g_sigma_vs_towerarea_ratio1079->SetStats(0);
   Graph_g_sigma_vs_towerarea_ratio1079->SetLineWidth(2);
   Graph_g_sigma_vs_towerarea_ratio1079->SetMarkerStyle(20);
   Graph_g_sigma_vs_towerarea_ratio1079->SetMarkerSize(1.2);
   Graph_g_sigma_vs_towerarea_ratio1079->GetXaxis()->SetTitle("A^{window} / A^{1 #times 1} ");
   Graph_g_sigma_vs_towerarea_ratio1079->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_vs_towerarea_ratio1079->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_vs_towerarea_ratio1079->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1079->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1079->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_vs_towerarea_ratio1079->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_vs_towerarea_ratio1079->GetYaxis()->SetTitle("#bar{#sigma} / Fit ");
   Graph_g_sigma_vs_towerarea_ratio1079->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_vs_towerarea_ratio1079->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1079->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1079->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_vs_towerarea_ratio1079->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_vs_towerarea_ratio1079->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_vs_towerarea_ratio1079->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1079->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1079->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_vs_towerarea_ratio1079->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_vs_towerarea_ratio1079);
   
   
   TF1 *f11080 = new TF1("f1","[0]*(x^[1])",0,250, TF1::EAddToList::kNo);
   f11080->SetFillColor(19);
   f11080->SetFillStyle(0);
   f11080->SetMarkerStyle(20);
   f11080->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   f11080->SetLineColor(ci);
   f11080->SetLineStyle(2);
   f11080->SetLineWidth(2);
   f11080->SetChisquare(36557.21);
   f11080->SetNDF(8);
   f11080->GetXaxis()->SetLabelFont(42);
   f11080->GetXaxis()->SetLabelSize(0.05);
   f11080->GetXaxis()->SetTitleSize(0.05);
   f11080->GetXaxis()->SetTitleOffset(1.4);
   f11080->GetXaxis()->SetTitleFont(42);
   f11080->GetYaxis()->SetLabelFont(42);
   f11080->GetYaxis()->SetLabelSize(0.05);
   f11080->GetYaxis()->SetTitleSize(0.05);
   f11080->GetYaxis()->SetTitleOffset(1.4);
   f11080->GetYaxis()->SetTitleFont(42);
   f11080->SetParameter(0,0.3163723);
   f11080->SetParError(0,0);
   f11080->SetParLimits(0,0.3163723,0.3163723);
   f11080->SetParameter(1,0.5636804);
   f11080->SetParError(1,5.578154e-05);
   f11080->SetParLimits(1,0,0);
   f11080->SetParent(gre);
   gre->GetListOfFunctions()->Add(f11080);
   gre->Draw("ap");
   c2->Modified();
   c2->SetSelected(c2);
}
