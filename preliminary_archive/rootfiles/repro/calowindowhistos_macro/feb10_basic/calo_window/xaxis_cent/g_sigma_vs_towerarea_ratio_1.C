#ifdef __CLING__
#pragma cling optimize(0)
#endif
void g_sigma_vs_towerarea_ratio_1()
{
//=========Macro generated from canvas: c2/c2
//=========  (Fri Jan  1 04:33:48 2027) by ROOT version 6.32.06
   TCanvas *c2 = new TCanvas("c2", "c2",1,1,800,576);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c2->Range(-50.10633,0.7764889,263.0582,1.06629);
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
   
   Double_t g_sigma_vs_towerarea_ratio_fx1039[9] = { 1, 4, 12, 30, 56, 90, 132, 169, 225 };
   Double_t g_sigma_vs_towerarea_ratio_fy1039[9] = { 1, 0.9982201, 1.00343, 1.019588, 1.030444, 1.028079, 1.010338, 0.9768949, 0.8501985 };
   Double_t g_sigma_vs_towerarea_ratio_fex1039[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_vs_towerarea_ratio_fey1039[9] = { 0.0001171083, 0.0002722318, 0.0005835035, 0.001258017, 0.002277557, 0.003634992, 0.005161712, 0.006386135, 0.008262778 };
   TGraphErrors *gre = new TGraphErrors(9,g_sigma_vs_towerarea_ratio_fx1039,g_sigma_vs_towerarea_ratio_fy1039,g_sigma_vs_towerarea_ratio_fex1039,g_sigma_vs_towerarea_ratio_fey1039);
   gre->SetName("g_sigma_vs_towerarea_ratio");
   gre->SetTitle("Graph");
   gre->SetFillStyle(1000);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_sigma_vs_towerarea_ratio1039 = new TH1F("Graph_g_sigma_vs_towerarea_ratio1039","Graph",100,0,247.4);
   Graph_g_sigma_vs_towerarea_ratio1039->SetMinimum(0.8228571);
   Graph_g_sigma_vs_towerarea_ratio1039->SetMaximum(1.0518);
   Graph_g_sigma_vs_towerarea_ratio1039->SetDirectory(nullptr);
   Graph_g_sigma_vs_towerarea_ratio1039->SetStats(0);
   Graph_g_sigma_vs_towerarea_ratio1039->SetLineWidth(2);
   Graph_g_sigma_vs_towerarea_ratio1039->SetMarkerStyle(20);
   Graph_g_sigma_vs_towerarea_ratio1039->SetMarkerSize(1.2);
   Graph_g_sigma_vs_towerarea_ratio1039->GetXaxis()->SetTitle("A^{window} / A^{1 #times 1} ");
   Graph_g_sigma_vs_towerarea_ratio1039->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_vs_towerarea_ratio1039->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_vs_towerarea_ratio1039->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1039->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1039->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_vs_towerarea_ratio1039->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_vs_towerarea_ratio1039->GetYaxis()->SetTitle("#bar{#sigma} / Fit ");
   Graph_g_sigma_vs_towerarea_ratio1039->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_vs_towerarea_ratio1039->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1039->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1039->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_vs_towerarea_ratio1039->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_vs_towerarea_ratio1039->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_vs_towerarea_ratio1039->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1039->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1039->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_vs_towerarea_ratio1039->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_vs_towerarea_ratio1039);
   
   
   TF1 *f11040 = new TF1("f1","[0]*(x^[1])",0,250, TF1::EAddToList::kNo);
   f11040->SetFillColor(19);
   f11040->SetFillStyle(0);
   f11040->SetMarkerStyle(20);
   f11040->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   f11040->SetLineColor(ci);
   f11040->SetLineStyle(2);
   f11040->SetLineWidth(2);
   f11040->SetChisquare(43901.08);
   f11040->SetNDF(8);
   f11040->GetXaxis()->SetLabelFont(42);
   f11040->GetXaxis()->SetLabelSize(0.05);
   f11040->GetXaxis()->SetTitleSize(0.05);
   f11040->GetXaxis()->SetTitleOffset(1.4);
   f11040->GetXaxis()->SetTitleFont(42);
   f11040->GetYaxis()->SetLabelFont(42);
   f11040->GetYaxis()->SetLabelSize(0.05);
   f11040->GetYaxis()->SetTitleSize(0.05);
   f11040->GetYaxis()->SetTitleOffset(1.4);
   f11040->GetYaxis()->SetTitleFont(42);
   f11040->SetParameter(0,0.4620842);
   f11040->SetParError(0,0);
   f11040->SetParLimits(0,0.4620842,0.4620842);
   f11040->SetParameter(1,0.5709532);
   f11040->SetParError(1,4.78898e-05);
   f11040->SetParLimits(1,0,0);
   f11040->SetParent(gre);
   gre->GetListOfFunctions()->Add(f11040);
   gre->Draw("ap");
   c2->Modified();
   c2->SetSelected(c2);
}
