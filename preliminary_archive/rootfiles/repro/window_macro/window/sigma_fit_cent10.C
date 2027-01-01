#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent10()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:27 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-4.495917,227.8704,25.47686);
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
   
   Double_t g_sigma_cent10_fx1011[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent10_fy1011[8] = { 1, 2.201335, 4.144973, 7.119303, 10.29766, 13.49998, 16.54408, 18.44479 };
   Double_t g_sigma_cent10_fex1011[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent10_fey1011[8] = { 0.0006980918, 0.001607101, 0.003364432, 0.006993371, 0.01232789, 0.01929089, 0.0269511, 0.03292609 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent10_fx1011,g_sigma_cent10_fy1011,g_sigma_cent10_fex1011,g_sigma_cent10_fey1011);
   gre->SetName("g_sigma_cent10");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent101011 = new TH1F("Graph_g_sigma_cent101011","Graph",100,0,185.8);
   Graph_g_sigma_cent101011->SetMinimum(0);
   Graph_g_sigma_cent101011->SetMaximum(23.97822);
   Graph_g_sigma_cent101011->SetDirectory(nullptr);
   Graph_g_sigma_cent101011->SetStats(0);
   Graph_g_sigma_cent101011->SetLineWidth(2);
   Graph_g_sigma_cent101011->SetMarkerStyle(20);
   Graph_g_sigma_cent101011->SetMarkerSize(1.2);
   Graph_g_sigma_cent101011->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent101011->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent101011->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent101011->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent101011->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent101011->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent101011->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent101011->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent101011->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent101011->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent101011->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent101011->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent101011->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent101011->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent101011->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent101011->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent101011->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent101011->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent101011->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent101011->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent101011);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma11 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma11->SetFillColor(19);
   fit_sigma11->SetFillStyle(0);
   fit_sigma11->SetMarkerStyle(20);
   fit_sigma11->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma11->SetLineColor(ci);
   fit_sigma11->SetLineStyle(2);
   fit_sigma11->SetLineWidth(2);
   fit_sigma11->GetXaxis()->SetLabelFont(42);
   fit_sigma11->GetXaxis()->SetLabelSize(0.05);
   fit_sigma11->GetXaxis()->SetTitleSize(0.05);
   fit_sigma11->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma11->GetXaxis()->SetTitleFont(42);
   fit_sigma11->GetYaxis()->SetLabelFont(42);
   fit_sigma11->GetYaxis()->SetLabelSize(0.05);
   fit_sigma11->GetYaxis()->SetTitleSize(0.05);
   fit_sigma11->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma11->GetYaxis()->SetTitleFont(42);
   fit_sigma11->SetParameter(0,0.5749289);
   fit_sigma11->SetParError(0,0);
   fit_sigma11->SetParLimits(0,0,0);
   fit_sigma11->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"20-22% Central");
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
