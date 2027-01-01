#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent0()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:26 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-4.14776,227.8704,23.50397);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_sigma_cent0_fx1001[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent0_fy1001[8] = { 1, 2.198047, 4.110543, 6.957448, 9.891051, 12.74165, 15.38803, 17.01645 };
   Double_t g_sigma_cent0_fex1001[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent0_fey1001[8] = { 0.0006314365, 0.001479339, 0.003262329, 0.007232662, 0.01325412, 0.0212882, 0.03042137, 0.038038 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent0_fx1001,g_sigma_cent0_fy1001,g_sigma_cent0_fex1001,g_sigma_cent0_fey1001);
   gre->SetName("g_sigma_cent0");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent01001 = new TH1F("Graph_g_sigma_cent01001","Graph",100,0,185.8);
   Graph_g_sigma_cent01001->SetMinimum(0);
   Graph_g_sigma_cent01001->SetMaximum(22.12139);
   Graph_g_sigma_cent01001->SetDirectory(nullptr);
   Graph_g_sigma_cent01001->SetStats(0);
   Graph_g_sigma_cent01001->SetLineWidth(2);
   Graph_g_sigma_cent01001->SetMarkerStyle(20);
   Graph_g_sigma_cent01001->SetMarkerSize(1.2);
   Graph_g_sigma_cent01001->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent01001->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent01001->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent01001->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent01001->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent01001->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent01001->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent01001->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent01001->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent01001->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent01001->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent01001->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent01001->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent01001->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent01001->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent01001->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent01001->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent01001->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent01001->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent01001->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent01001);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma1 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma1->SetFillColor(19);
   fit_sigma1->SetFillStyle(0);
   fit_sigma1->SetMarkerStyle(20);
   fit_sigma1->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma1->SetLineColor(ci);
   fit_sigma1->SetLineStyle(2);
   fit_sigma1->SetLineWidth(2);
   fit_sigma1->GetXaxis()->SetLabelFont(42);
   fit_sigma1->GetXaxis()->SetLabelSize(0.05);
   fit_sigma1->GetXaxis()->SetTitleSize(0.05);
   fit_sigma1->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma1->GetXaxis()->SetTitleFont(42);
   fit_sigma1->GetYaxis()->SetLabelFont(42);
   fit_sigma1->GetYaxis()->SetLabelSize(0.05);
   fit_sigma1->GetYaxis()->SetTitleSize(0.05);
   fit_sigma1->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma1->GetYaxis()->SetTitleFont(42);
   fit_sigma1->SetParameter(0,0.5658039);
   fit_sigma1->SetParError(0,0);
   fit_sigma1->SetParLimits(0,0,0);
   fit_sigma1->Draw("SAME");
   TLatex *   tex = new TLatex(0.19,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.79,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.73,"0-2% Central");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.67,"k_{fit} = 0.57");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
