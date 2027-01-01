#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent13()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:27 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-4.449196,227.8704,25.21211);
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
   
   Double_t g_sigma_cent13_fx1014[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent13_fy1014[8] = { 1, 2.197285, 4.127369, 7.068389, 10.20746, 13.37129, 16.37429, 18.25311 };
   Double_t g_sigma_cent13_fex1014[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent13_fey1014[8] = { 0.0007748455, 0.001775278, 0.003661272, 0.007441264, 0.01286561, 0.01990699, 0.0277091, 0.03379683 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent13_fx1014,g_sigma_cent13_fy1014,g_sigma_cent13_fex1014,g_sigma_cent13_fey1014);
   gre->SetName("g_sigma_cent13");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent131014 = new TH1F("Graph_g_sigma_cent131014","Graph",100,0,185.8);
   Graph_g_sigma_cent131014->SetMinimum(0);
   Graph_g_sigma_cent131014->SetMaximum(23.72905);
   Graph_g_sigma_cent131014->SetDirectory(nullptr);
   Graph_g_sigma_cent131014->SetStats(0);
   Graph_g_sigma_cent131014->SetLineWidth(2);
   Graph_g_sigma_cent131014->SetMarkerStyle(20);
   Graph_g_sigma_cent131014->SetMarkerSize(1.2);
   Graph_g_sigma_cent131014->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent131014->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent131014->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent131014->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent131014->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent131014->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent131014->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent131014->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent131014->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent131014->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent131014->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent131014->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent131014->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent131014->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent131014->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent131014->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent131014->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent131014->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent131014->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent131014->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent131014);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma14 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma14->SetFillColor(19);
   fit_sigma14->SetFillStyle(0);
   fit_sigma14->SetMarkerStyle(20);
   fit_sigma14->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma14->SetLineColor(ci);
   fit_sigma14->SetLineStyle(2);
   fit_sigma14->SetLineWidth(2);
   fit_sigma14->GetXaxis()->SetLabelFont(42);
   fit_sigma14->GetXaxis()->SetLabelSize(0.05);
   fit_sigma14->GetXaxis()->SetTitleSize(0.05);
   fit_sigma14->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma14->GetXaxis()->SetTitleFont(42);
   fit_sigma14->GetYaxis()->SetLabelFont(42);
   fit_sigma14->GetYaxis()->SetLabelSize(0.05);
   fit_sigma14->GetYaxis()->SetTitleSize(0.05);
   fit_sigma14->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma14->GetYaxis()->SetTitleFont(42);
   fit_sigma14->SetParameter(0,0.5729405);
   fit_sigma14->SetParError(0,0);
   fit_sigma14->SetParLimits(0,0,0);
   fit_sigma14->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"26-28% Central");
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
