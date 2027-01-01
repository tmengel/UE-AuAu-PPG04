#ifdef __CLING__
#pragma cling optimize(0)
#endif
void g_sigma_vs_towerarea_ratio_6()
{
//=========Macro generated from canvas: c2/c2
//=========  (Fri Jan  1 04:44:36 2027) by ROOT version 6.32.06
   TCanvas *c2 = new TCanvas("c2", "c2",1,1,800,576);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c2->Range(-50.10633,0.7805381,263.0582,1.072801);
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
   
   Double_t g_sigma_vs_towerarea_ratio_fx1139[9] = { 1, 4, 12, 30, 56, 90, 132, 169, 225 };
   Double_t g_sigma_vs_towerarea_ratio_fy1139[9] = { 1, 1.017809, 1.030081, 1.038392, 1.036082, 1.021121, 0.9926896, 0.9563327, 0.849137 };
   Double_t g_sigma_vs_towerarea_ratio_fex1139[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_vs_towerarea_ratio_fey1139[9] = { 6.457482e-05, 0.0001493089, 0.0002978287, 0.0005555541, 0.0008821669, 0.001278746, 0.001709957, 0.002054862, 0.002596245 };
   TGraphErrors *gre = new TGraphErrors(9,g_sigma_vs_towerarea_ratio_fx1139,g_sigma_vs_towerarea_ratio_fy1139,g_sigma_vs_towerarea_ratio_fex1139,g_sigma_vs_towerarea_ratio_fey1139);
   gre->SetName("g_sigma_vs_towerarea_ratio");
   gre->SetTitle("Graph");
   gre->SetFillStyle(1000);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_sigma_vs_towerarea_ratio1139 = new TH1F("Graph_g_sigma_vs_towerarea_ratio1139","Graph",100,0,247.4);
   Graph_g_sigma_vs_towerarea_ratio1139->SetMinimum(0.8273002);
   Graph_g_sigma_vs_towerarea_ratio1139->SetMaximum(1.058188);
   Graph_g_sigma_vs_towerarea_ratio1139->SetDirectory(nullptr);
   Graph_g_sigma_vs_towerarea_ratio1139->SetStats(0);
   Graph_g_sigma_vs_towerarea_ratio1139->SetLineWidth(2);
   Graph_g_sigma_vs_towerarea_ratio1139->SetMarkerStyle(20);
   Graph_g_sigma_vs_towerarea_ratio1139->SetMarkerSize(1.2);
   Graph_g_sigma_vs_towerarea_ratio1139->GetXaxis()->SetTitle("A^{window} / A^{1 #times 1} ");
   Graph_g_sigma_vs_towerarea_ratio1139->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_vs_towerarea_ratio1139->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_vs_towerarea_ratio1139->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1139->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1139->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_vs_towerarea_ratio1139->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_vs_towerarea_ratio1139->GetYaxis()->SetTitle("#bar{#sigma} / Fit ");
   Graph_g_sigma_vs_towerarea_ratio1139->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_vs_towerarea_ratio1139->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1139->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1139->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_vs_towerarea_ratio1139->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_vs_towerarea_ratio1139->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_vs_towerarea_ratio1139->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1139->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1139->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_vs_towerarea_ratio1139->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_vs_towerarea_ratio1139);
   
   
   TF1 *f11140 = new TF1("f1","[0]*(x^[1])",0,250, TF1::EAddToList::kNo);
   f11140->SetFillColor(19);
   f11140->SetFillStyle(0);
   f11140->SetMarkerStyle(20);
   f11140->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   f11140->SetLineColor(ci);
   f11140->SetLineStyle(2);
   f11140->SetLineWidth(2);
   f11140->SetChisquare(48151.96);
   f11140->SetNDF(8);
   f11140->GetXaxis()->SetLabelFont(42);
   f11140->GetXaxis()->SetLabelSize(0.05);
   f11140->GetXaxis()->SetTitleSize(0.05);
   f11140->GetXaxis()->SetTitleOffset(1.4);
   f11140->GetXaxis()->SetTitleFont(42);
   f11140->GetYaxis()->SetLabelFont(42);
   f11140->GetYaxis()->SetLabelSize(0.05);
   f11140->GetYaxis()->SetTitleSize(0.05);
   f11140->GetYaxis()->SetTitleOffset(1.4);
   f11140->GetYaxis()->SetTitleFont(42);
   f11140->SetParameter(0,0.1681713);
   f11140->SetParError(0,0);
   f11140->SetParLimits(0,0.1681713,0.1681713);
   f11140->SetParameter(1,0.530819);
   f11140->SetParError(1,5.924665e-05);
   f11140->SetParLimits(1,0,0);
   f11140->SetParent(gre);
   gre->GetListOfFunctions()->Add(f11140);
   gre->Draw("ap");
   c2->Modified();
   c2->SetSelected(c2);
}
