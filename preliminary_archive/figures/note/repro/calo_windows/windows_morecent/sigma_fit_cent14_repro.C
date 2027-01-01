#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent14()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:27 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-4.417377,227.8704,25.0318);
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
   
   Double_t g_sigma_cent14_fx1015[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent14_fy1015[8] = { 1, 2.195521, 4.120168, 7.046007, 10.164, 13.30217, 16.27226, 18.12257 };
   Double_t g_sigma_cent14_fex1015[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent14_fey1015[8] = { 0.0007843468, 0.001798475, 0.003702645, 0.007492442, 0.01290011, 0.01989892, 0.02769951, 0.03382389 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent14_fx1015,g_sigma_cent14_fy1015,g_sigma_cent14_fex1015,g_sigma_cent14_fey1015);
   gre->SetName("g_sigma_cent14");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent141015 = new TH1F("Graph_g_sigma_cent141015","Graph",100,0,185.8);
   Graph_g_sigma_cent141015->SetMinimum(0);
   Graph_g_sigma_cent141015->SetMaximum(23.55934);
   Graph_g_sigma_cent141015->SetDirectory(nullptr);
   Graph_g_sigma_cent141015->SetStats(0);
   Graph_g_sigma_cent141015->SetLineWidth(2);
   Graph_g_sigma_cent141015->SetMarkerStyle(20);
   Graph_g_sigma_cent141015->SetMarkerSize(1.2);
   Graph_g_sigma_cent141015->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent141015->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent141015->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent141015->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent141015->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent141015->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent141015->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent141015->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent141015->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent141015->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent141015->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent141015->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent141015->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent141015->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent141015->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent141015->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent141015->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent141015->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent141015->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent141015->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent141015);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma15 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma15->SetFillColor(19);
   fit_sigma15->SetFillStyle(0);
   fit_sigma15->SetMarkerStyle(20);
   fit_sigma15->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma15->SetLineColor(ci);
   fit_sigma15->SetLineStyle(2);
   fit_sigma15->SetLineWidth(2);
   fit_sigma15->GetXaxis()->SetLabelFont(42);
   fit_sigma15->GetXaxis()->SetLabelSize(0.05);
   fit_sigma15->GetXaxis()->SetTitleSize(0.05);
   fit_sigma15->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma15->GetXaxis()->SetTitleFont(42);
   fit_sigma15->GetYaxis()->SetLabelFont(42);
   fit_sigma15->GetYaxis()->SetLabelSize(0.05);
   fit_sigma15->GetYaxis()->SetTitleSize(0.05);
   fit_sigma15->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma15->GetYaxis()->SetTitleFont(42);
   fit_sigma15->SetParameter(0,0.57189);
   fit_sigma15->SetParError(0,0);
   fit_sigma15->SetParLimits(0,0,0);
   fit_sigma15->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"28-30% Central");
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
