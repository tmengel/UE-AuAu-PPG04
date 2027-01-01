#ifdef __CLING__
#pragma cling optimize(0)
#endif
void g_sigma_vs_towerarea_ratio_7()
{
//=========Macro generated from canvas: c2/c2
//=========  (Fri Jan  1 04:33:51 2027) by ROOT version 6.32.06
   TCanvas *c2 = new TCanvas("c2", "c2",1,1,800,576);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c2->Range(-50.10633,0.7829383,263.0582,1.070815);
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
   
   Double_t g_sigma_vs_towerarea_ratio_fx1159[9] = { 1, 4, 12, 30, 56, 90, 132, 169, 225 };
   Double_t g_sigma_vs_towerarea_ratio_fy1159[9] = { 1, 1.017985, 1.030373, 1.037051, 1.033543, 1.018028, 0.9886851, 0.9523876, 0.8499627 };
   Double_t g_sigma_vs_towerarea_ratio_fex1159[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_vs_towerarea_ratio_fey1159[9] = { 4.797251e-05, 0.0001118141, 0.0002239722, 0.0004190432, 0.0006663597, 0.0009663246, 0.001295713, 0.001565438, 0.002012204 };
   TGraphErrors *gre = new TGraphErrors(9,g_sigma_vs_towerarea_ratio_fx1159,g_sigma_vs_towerarea_ratio_fy1159,g_sigma_vs_towerarea_ratio_fex1159,g_sigma_vs_towerarea_ratio_fey1159);
   gre->SetName("g_sigma_vs_towerarea_ratio");
   gre->SetTitle("Graph");
   gre->SetFillStyle(1000);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.2);
   
   TH1F *Graph_g_sigma_vs_towerarea_ratio1159 = new TH1F("Graph_g_sigma_vs_towerarea_ratio1159","Graph",100,0,247.4);
   Graph_g_sigma_vs_towerarea_ratio1159->SetMinimum(0.8289986);
   Graph_g_sigma_vs_towerarea_ratio1159->SetMaximum(1.056422);
   Graph_g_sigma_vs_towerarea_ratio1159->SetDirectory(nullptr);
   Graph_g_sigma_vs_towerarea_ratio1159->SetStats(0);
   Graph_g_sigma_vs_towerarea_ratio1159->SetLineWidth(2);
   Graph_g_sigma_vs_towerarea_ratio1159->SetMarkerStyle(20);
   Graph_g_sigma_vs_towerarea_ratio1159->SetMarkerSize(1.2);
   Graph_g_sigma_vs_towerarea_ratio1159->GetXaxis()->SetTitle("A^{window} / A^{1 #times 1} ");
   Graph_g_sigma_vs_towerarea_ratio1159->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_vs_towerarea_ratio1159->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_vs_towerarea_ratio1159->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1159->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1159->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_vs_towerarea_ratio1159->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_vs_towerarea_ratio1159->GetYaxis()->SetTitle("#bar{#sigma} / Fit ");
   Graph_g_sigma_vs_towerarea_ratio1159->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_vs_towerarea_ratio1159->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1159->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1159->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_vs_towerarea_ratio1159->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_vs_towerarea_ratio1159->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_vs_towerarea_ratio1159->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1159->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_vs_towerarea_ratio1159->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_vs_towerarea_ratio1159->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_vs_towerarea_ratio1159);
   
   
   TF1 *f11160 = new TF1("f1","[0]*(x^[1])",0,250, TF1::EAddToList::kNo);
   f11160->SetFillColor(19);
   f11160->SetFillStyle(0);
   f11160->SetMarkerStyle(20);
   f11160->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   f11160->SetLineColor(ci);
   f11160->SetLineStyle(2);
   f11160->SetLineWidth(2);
   f11160->SetChisquare(51807.36);
   f11160->SetNDF(8);
   f11160->GetXaxis()->SetLabelFont(42);
   f11160->GetXaxis()->SetLabelSize(0.05);
   f11160->GetXaxis()->SetTitleSize(0.05);
   f11160->GetXaxis()->SetTitleOffset(1.4);
   f11160->GetXaxis()->SetTitleFont(42);
   f11160->GetYaxis()->SetLabelFont(42);
   f11160->GetYaxis()->SetLabelSize(0.05);
   f11160->GetYaxis()->SetTitleSize(0.05);
   f11160->GetYaxis()->SetTitleOffset(1.4);
   f11160->GetYaxis()->SetTitleFont(42);
   f11160->SetParameter(0,0.1409025);
   f11160->SetParError(0,0);
   f11160->SetParLimits(0,0.1409025,0.1409025);
   f11160->SetParameter(1,0.5210696);
   f11160->SetParError(1,5.588513e-05);
   f11160->SetParLimits(1,0,0);
   f11160->SetParent(gre);
   gre->GetListOfFunctions()->Add(f11160);
   gre->Draw("ap");
   c2->Modified();
   c2->SetSelected(c2);
}
