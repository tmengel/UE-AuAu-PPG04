#ifdef __CLING__
#pragma cling optimize(0)
#endif
void g_sigma_vs_towerarea_ratio_0()
{
//=========Macro generated from canvas: c2/c2
//=========  (Fri Jan  1 04:33:48 2027) by ROOT version 6.32.06
   TCanvas *c2 = new TCanvas("c2", "c2",1,1,800,576);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c2->Range(-50.10633,0.7599444,263.0582,1.065545);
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
   
   Double_t g_sigma_vs_towerarea_ratio_fx1019[9] = { 1, 4, 12, 30, 56, 90, 132, 169, 225 };
   Double_t g_sigma_vs_towerarea_ratio_fy1019[9] = { 1, 1.004438, 1.011295, 1.02379, 1.027652, 1.017727, 0.9942911, 0.9583833, 0.8384111 };
   Double_t g_sigma_vs_towerarea_ratio_fex1019[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_vs_towerarea_ratio_fey1019[9] = { 0.0001250036, 0.0002905693, 0.0006262782, 0.001366257, 0.002494746, 0.004010323, 0.005735638, 0.007159087, 0.00945181 };
   TGraphErrors *gre = new TGraphErrors(9,g_sigma_vs_towerarea_ratio_fx1019,g_sigma_vs_towerarea_ratio_fy1019,g_sigma_vs_towerarea_ratio_fex1019,g_sigma_vs_towerarea_ratio_fey1019);
   gre->SetName("g_sigma_vs_towerarea_ratio");
   gre->SetTitle("Graph");
   gre->SetFillStyle(1000);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_sigma_vs_towerarea_ratio1019 = new TH1F("Graph_g_sigma_vs_towerarea_ratio1019","Graph",100,0,247.4);
   Graph_g_sigma_vs_towerarea_ratio1019->SetMinimum(0.8088406);
   Graph_g_sigma_vs_towerarea_ratio1019->SetMaximum(1.050265);
   Graph_g_sigma_vs_towerarea_ratio1019->SetDirectory(nullptr);
   Graph_g_sigma_vs_towerarea_ratio1019->SetStats(0);
   Graph_g_sigma_vs_towerarea_ratio1019->SetLineWidth(2);
   Graph_g_sigma_vs_towerarea_ratio1019->SetMarkerStyle(20);
   Graph_g_sigma_vs_towerarea_ratio1019->SetMarkerSize(1.2);
   Graph_g_sigma_vs_towerarea_ratio1019->GetXaxis()->SetTitle("A^{window} / A^{1 #times 1} ");
   Graph_g_sigma_vs_towerarea_ratio1019->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_vs_towerarea_ratio1019->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_vs_towerarea_ratio1019->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1019->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1019->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_vs_towerarea_ratio1019->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_vs_towerarea_ratio1019->GetYaxis()->SetTitle("#bar{#sigma} / Fit ");
   Graph_g_sigma_vs_towerarea_ratio1019->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_vs_towerarea_ratio1019->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1019->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1019->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_vs_towerarea_ratio1019->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_vs_towerarea_ratio1019->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_vs_towerarea_ratio1019->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1019->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1019->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_vs_towerarea_ratio1019->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_vs_towerarea_ratio1019);
   
   
   TF1 *f11020 = new TF1("f1","[0]*(x^[1])",0,250, TF1::EAddToList::kNo);
   f11020->SetFillColor(19);
   f11020->SetFillStyle(0);
   f11020->SetMarkerStyle(20);
   f11020->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   f11020->SetLineColor(ci);
   f11020->SetLineStyle(2);
   f11020->SetLineWidth(2);
   f11020->SetChisquare(54546.57);
   f11020->SetNDF(8);
   f11020->GetXaxis()->SetLabelFont(42);
   f11020->GetXaxis()->SetLabelSize(0.05);
   f11020->GetXaxis()->SetTitleSize(0.05);
   f11020->GetXaxis()->SetTitleOffset(1.4);
   f11020->GetXaxis()->SetTitleFont(42);
   f11020->GetYaxis()->SetLabelFont(42);
   f11020->GetYaxis()->SetLabelSize(0.05);
   f11020->GetYaxis()->SetTitleSize(0.05);
   f11020->GetYaxis()->SetTitleOffset(1.4);
   f11020->GetYaxis()->SetTitleFont(42);
   f11020->SetParameter(0,0.5495561);
   f11020->SetParError(0,0);
   f11020->SetParLimits(0,0.5495561,0.5495561);
   f11020->SetParameter(1,0.565463);
   f11020->SetParError(1,4.514014e-05);
   f11020->SetParLimits(1,0,0);
   f11020->SetParent(gre);
   gre->GetListOfFunctions()->Add(f11020);
   gre->Draw("ap");
   c2->Modified();
   c2->SetSelected(c2);
}
