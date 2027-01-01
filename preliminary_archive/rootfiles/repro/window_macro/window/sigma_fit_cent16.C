#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent16()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:27 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-4.326762,227.8704,24.51832);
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
   
   Double_t g_sigma_cent16_fx1017[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent16_fy1017[8] = { 1, 2.190228, 4.097538, 6.978925, 10.02845, 13.07756, 15.95646, 17.75082 };
   Double_t g_sigma_cent16_fex1017[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent16_fey1017[8] = { 0.0008391233, 0.001908315, 0.003871669, 0.007671198, 0.01301454, 0.01986315, 0.02742263, 0.03328283 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent16_fx1017,g_sigma_cent16_fy1017,g_sigma_cent16_fex1017,g_sigma_cent16_fey1017);
   gre->SetName("g_sigma_cent16");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent161017 = new TH1F("Graph_g_sigma_cent161017","Graph",100,0,185.8);
   Graph_g_sigma_cent161017->SetMinimum(0);
   Graph_g_sigma_cent161017->SetMaximum(23.07606);
   Graph_g_sigma_cent161017->SetDirectory(nullptr);
   Graph_g_sigma_cent161017->SetStats(0);
   Graph_g_sigma_cent161017->SetLineWidth(2);
   Graph_g_sigma_cent161017->SetMarkerStyle(20);
   Graph_g_sigma_cent161017->SetMarkerSize(1.2);
   Graph_g_sigma_cent161017->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent161017->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent161017->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent161017->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent161017->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent161017->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent161017->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent161017->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent161017->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent161017->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent161017->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent161017->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent161017->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent161017->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent161017->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent161017->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent161017->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent161017->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent161017->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent161017->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent161017);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma17 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma17->SetFillColor(19);
   fit_sigma17->SetFillStyle(0);
   fit_sigma17->SetMarkerStyle(20);
   fit_sigma17->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma17->SetLineColor(ci);
   fit_sigma17->SetLineStyle(2);
   fit_sigma17->SetLineWidth(2);
   fit_sigma17->GetXaxis()->SetLabelFont(42);
   fit_sigma17->GetXaxis()->SetLabelSize(0.05);
   fit_sigma17->GetXaxis()->SetTitleSize(0.05);
   fit_sigma17->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma17->GetXaxis()->SetTitleFont(42);
   fit_sigma17->GetYaxis()->SetLabelFont(42);
   fit_sigma17->GetYaxis()->SetLabelSize(0.05);
   fit_sigma17->GetYaxis()->SetTitleSize(0.05);
   fit_sigma17->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma17->GetYaxis()->SetTitleFont(42);
   fit_sigma17->SetParameter(0,0.5685777);
   fit_sigma17->SetParError(0,0);
   fit_sigma17->SetParLimits(0,0,0);
   fit_sigma17->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"32-34% Central");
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
