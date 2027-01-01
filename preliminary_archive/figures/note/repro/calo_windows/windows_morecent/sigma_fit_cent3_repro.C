#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent3()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:26 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-4.288376,227.8704,24.3008);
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
   
   Double_t g_sigma_cent3_fx1004[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent3_fy1004[8] = { 1, 2.200599, 4.127707, 7.0276, 10.05849, 13.05208, 15.86049, 17.59334 };
   Double_t g_sigma_cent3_fex1004[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent3_fey1004[8] = { 0.0005609582, 0.001293769, 0.002735172, 0.005788159, 0.01033077, 0.01637581, 0.02323722, 0.02881509 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent3_fx1004,g_sigma_cent3_fy1004,g_sigma_cent3_fex1004,g_sigma_cent3_fey1004);
   gre->SetName("g_sigma_cent3");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent31004 = new TH1F("Graph_g_sigma_cent31004","Graph",100,0,185.8);
   Graph_g_sigma_cent31004->SetMinimum(0);
   Graph_g_sigma_cent31004->SetMaximum(22.87134);
   Graph_g_sigma_cent31004->SetDirectory(nullptr);
   Graph_g_sigma_cent31004->SetStats(0);
   Graph_g_sigma_cent31004->SetLineWidth(2);
   Graph_g_sigma_cent31004->SetMarkerStyle(20);
   Graph_g_sigma_cent31004->SetMarkerSize(1.2);
   Graph_g_sigma_cent31004->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent31004->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent31004->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent31004->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent31004->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent31004->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent31004->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent31004->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent31004->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent31004->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent31004->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent31004->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent31004->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent31004->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent31004->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent31004->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent31004->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent31004->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent31004->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent31004->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent31004);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma4 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma4->SetFillColor(19);
   fit_sigma4->SetFillStyle(0);
   fit_sigma4->SetMarkerStyle(20);
   fit_sigma4->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma4->SetLineColor(ci);
   fit_sigma4->SetLineStyle(2);
   fit_sigma4->SetLineWidth(2);
   fit_sigma4->GetXaxis()->SetLabelFont(42);
   fit_sigma4->GetXaxis()->SetLabelSize(0.05);
   fit_sigma4->GetXaxis()->SetTitleSize(0.05);
   fit_sigma4->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma4->GetXaxis()->SetTitleFont(42);
   fit_sigma4->GetYaxis()->SetLabelFont(42);
   fit_sigma4->GetYaxis()->SetLabelSize(0.05);
   fit_sigma4->GetYaxis()->SetTitleSize(0.05);
   fit_sigma4->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma4->GetYaxis()->SetTitleFont(42);
   fit_sigma4->SetParameter(0,0.5695077);
   fit_sigma4->SetParError(0,0);
   fit_sigma4->SetParLimits(0,0,0);
   fit_sigma4->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"6-8% Central");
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
