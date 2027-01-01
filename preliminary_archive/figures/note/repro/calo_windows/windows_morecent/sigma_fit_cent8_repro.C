#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent8()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:27 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-4.480147,227.8704,25.3875);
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
   
   Double_t g_sigma_cent8_fx1009[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent8_fy1009[8] = { 1, 2.202583, 4.147285, 7.117805, 10.28749, 13.47577, 16.50042, 18.38009 };
   Double_t g_sigma_cent8_fex1009[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent8_fey1009[8] = { 0.0006580472, 0.001512562, 0.003168165, 0.006612665, 0.01169502, 0.01840165, 0.02594025, 0.03193943 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent8_fx1009,g_sigma_cent8_fy1009,g_sigma_cent8_fex1009,g_sigma_cent8_fey1009);
   gre->SetName("g_sigma_cent8");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent81009 = new TH1F("Graph_g_sigma_cent81009","Graph",100,0,185.8);
   Graph_g_sigma_cent81009->SetMinimum(0);
   Graph_g_sigma_cent81009->SetMaximum(23.89412);
   Graph_g_sigma_cent81009->SetDirectory(nullptr);
   Graph_g_sigma_cent81009->SetStats(0);
   Graph_g_sigma_cent81009->SetLineWidth(2);
   Graph_g_sigma_cent81009->SetMarkerStyle(20);
   Graph_g_sigma_cent81009->SetMarkerSize(1.2);
   Graph_g_sigma_cent81009->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent81009->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent81009->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent81009->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent81009->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent81009->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent81009->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent81009->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent81009->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent81009->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent81009->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent81009->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent81009->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent81009->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent81009->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent81009->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent81009->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent81009->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent81009->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent81009->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent81009);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma9 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma9->SetFillColor(19);
   fit_sigma9->SetFillStyle(0);
   fit_sigma9->SetMarkerStyle(20);
   fit_sigma9->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma9->SetLineColor(ci);
   fit_sigma9->SetLineStyle(2);
   fit_sigma9->SetLineWidth(2);
   fit_sigma9->GetXaxis()->SetLabelFont(42);
   fit_sigma9->GetXaxis()->SetLabelSize(0.05);
   fit_sigma9->GetXaxis()->SetTitleSize(0.05);
   fit_sigma9->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma9->GetXaxis()->SetTitleFont(42);
   fit_sigma9->GetYaxis()->SetLabelFont(42);
   fit_sigma9->GetYaxis()->SetLabelSize(0.05);
   fit_sigma9->GetYaxis()->SetTitleSize(0.05);
   fit_sigma9->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma9->GetYaxis()->SetTitleFont(42);
   fit_sigma9->SetParameter(0,0.5747337);
   fit_sigma9->SetParError(0,0);
   fit_sigma9->SetParLimits(0,0,0);
   fit_sigma9->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"16-18% Central");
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
