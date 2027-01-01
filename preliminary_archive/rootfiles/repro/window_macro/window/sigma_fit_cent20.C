#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent20()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:28 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-4.132483,227.8704,23.4174);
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
   
   Double_t g_sigma_cent20_fx1021[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent20_fy1021[8] = { 1, 2.17837, 4.048226, 6.834527, 9.74246, 12.62054, 15.30111, 16.95378 };
   Double_t g_sigma_cent20_fex1021[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent20_fey1021[8] = { 0.0009362542, 0.002112481, 0.004211394, 0.00808042, 0.01331214, 0.01989892, 0.02709395, 0.03262503 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent20_fx1021,g_sigma_cent20_fy1021,g_sigma_cent20_fex1021,g_sigma_cent20_fey1021);
   gre->SetName("g_sigma_cent20");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent201021 = new TH1F("Graph_g_sigma_cent201021","Graph",100,0,185.8);
   Graph_g_sigma_cent201021->SetMinimum(0);
   Graph_g_sigma_cent201021->SetMaximum(22.03991);
   Graph_g_sigma_cent201021->SetDirectory(nullptr);
   Graph_g_sigma_cent201021->SetStats(0);
   Graph_g_sigma_cent201021->SetLineWidth(2);
   Graph_g_sigma_cent201021->SetMarkerStyle(20);
   Graph_g_sigma_cent201021->SetMarkerSize(1.2);
   Graph_g_sigma_cent201021->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent201021->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent201021->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent201021->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent201021->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent201021->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent201021->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent201021->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent201021->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent201021->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent201021->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent201021->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent201021->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent201021->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent201021->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent201021->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent201021->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent201021->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent201021->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent201021->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent201021);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma21 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma21->SetFillColor(19);
   fit_sigma21->SetFillStyle(0);
   fit_sigma21->SetMarkerStyle(20);
   fit_sigma21->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma21->SetLineColor(ci);
   fit_sigma21->SetLineStyle(2);
   fit_sigma21->SetLineWidth(2);
   fit_sigma21->GetXaxis()->SetLabelFont(42);
   fit_sigma21->GetXaxis()->SetLabelSize(0.05);
   fit_sigma21->GetXaxis()->SetTitleSize(0.05);
   fit_sigma21->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma21->GetXaxis()->SetTitleFont(42);
   fit_sigma21->GetYaxis()->SetLabelFont(42);
   fit_sigma21->GetYaxis()->SetLabelSize(0.05);
   fit_sigma21->GetYaxis()->SetTitleSize(0.05);
   fit_sigma21->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma21->GetYaxis()->SetTitleFont(42);
   fit_sigma21->SetParameter(0,0.5612822);
   fit_sigma21->SetParError(0,0);
   fit_sigma21->SetParLimits(0,0,0);
   fit_sigma21->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"40-42% Central");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.67,"k_{fit} = 0.56");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
