#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent17()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:28 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-4.291063,227.8704,24.31602);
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
   
   Double_t g_sigma_cent17_fx1018[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent17_fy1018[8] = { 1, 2.188111, 4.088574, 6.952342, 9.972313, 12.99009, 15.83451, 17.60436 };
   Double_t g_sigma_cent17_fex1018[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent17_fey1018[8] = { 0.0008664338, 0.001972643, 0.003998277, 0.007871867, 0.01323608, 0.02010147, 0.02762719, 0.03341434 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent17_fx1018,g_sigma_cent17_fy1018,g_sigma_cent17_fex1018,g_sigma_cent17_fey1018);
   gre->SetName("g_sigma_cent17");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent171018 = new TH1F("Graph_g_sigma_cent171018","Graph",100,0,185.8);
   Graph_g_sigma_cent171018->SetMinimum(0);
   Graph_g_sigma_cent171018->SetMaximum(22.88567);
   Graph_g_sigma_cent171018->SetDirectory(nullptr);
   Graph_g_sigma_cent171018->SetStats(0);
   Graph_g_sigma_cent171018->SetLineWidth(2);
   Graph_g_sigma_cent171018->SetMarkerStyle(20);
   Graph_g_sigma_cent171018->SetMarkerSize(1.2);
   Graph_g_sigma_cent171018->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent171018->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent171018->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent171018->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent171018->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent171018->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent171018->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent171018->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent171018->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent171018->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent171018->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent171018->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent171018->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent171018->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent171018->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent171018->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent171018->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent171018->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent171018->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent171018->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent171018);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma18 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma18->SetFillColor(19);
   fit_sigma18->SetFillStyle(0);
   fit_sigma18->SetMarkerStyle(20);
   fit_sigma18->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma18->SetLineColor(ci);
   fit_sigma18->SetLineStyle(2);
   fit_sigma18->SetLineWidth(2);
   fit_sigma18->GetXaxis()->SetLabelFont(42);
   fit_sigma18->GetXaxis()->SetLabelSize(0.05);
   fit_sigma18->GetXaxis()->SetTitleSize(0.05);
   fit_sigma18->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma18->GetXaxis()->SetTitleFont(42);
   fit_sigma18->GetYaxis()->SetLabelFont(42);
   fit_sigma18->GetYaxis()->SetLabelSize(0.05);
   fit_sigma18->GetYaxis()->SetTitleSize(0.05);
   fit_sigma18->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma18->GetYaxis()->SetTitleFont(42);
   fit_sigma18->SetParameter(0,0.5672252);
   fit_sigma18->SetParError(0,0);
   fit_sigma18->SetParLimits(0,0,0);
   fit_sigma18->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"34-36% Central");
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
