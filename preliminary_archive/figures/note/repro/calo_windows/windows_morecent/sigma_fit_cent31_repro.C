#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent31()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:29 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-3.583215,227.8704,20.30489);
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
   
   Double_t g_sigma_cent31_fx1032[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent31_fy1032[8] = { 1, 2.129549, 3.868399, 6.354332, 8.843659, 11.22361, 13.38143, 14.70037 };
   Double_t g_sigma_cent31_fex1032[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent31_fey1032[8] = { 0.001109953, 0.00247136, 0.004753344, 0.008521736, 0.0131009, 0.01853996, 0.02441201, 0.02902482 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent31_fx1032,g_sigma_cent31_fy1032,g_sigma_cent31_fex1032,g_sigma_cent31_fey1032);
   gre->SetName("g_sigma_cent31");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent311032 = new TH1F("Graph_g_sigma_cent311032","Graph",100,0,185.8);
   Graph_g_sigma_cent311032->SetMinimum(0);
   Graph_g_sigma_cent311032->SetMaximum(19.11048);
   Graph_g_sigma_cent311032->SetDirectory(nullptr);
   Graph_g_sigma_cent311032->SetStats(0);
   Graph_g_sigma_cent311032->SetLineWidth(2);
   Graph_g_sigma_cent311032->SetMarkerStyle(20);
   Graph_g_sigma_cent311032->SetMarkerSize(1.2);
   Graph_g_sigma_cent311032->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent311032->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent311032->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent311032->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent311032->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent311032->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent311032->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent311032->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent311032->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent311032->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent311032->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent311032->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent311032->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent311032->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent311032->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent311032->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent311032->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent311032->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent311032->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent311032->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent311032);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma32 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma32->SetFillColor(19);
   fit_sigma32->SetFillStyle(0);
   fit_sigma32->SetMarkerStyle(20);
   fit_sigma32->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma32->SetLineColor(ci);
   fit_sigma32->SetLineStyle(2);
   fit_sigma32->SetLineWidth(2);
   fit_sigma32->GetXaxis()->SetLabelFont(42);
   fit_sigma32->GetXaxis()->SetLabelSize(0.05);
   fit_sigma32->GetXaxis()->SetTitleSize(0.05);
   fit_sigma32->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma32->GetXaxis()->SetTitleFont(42);
   fit_sigma32->GetYaxis()->SetLabelFont(42);
   fit_sigma32->GetYaxis()->SetLabelSize(0.05);
   fit_sigma32->GetYaxis()->SetTitleSize(0.05);
   fit_sigma32->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma32->GetYaxis()->SetTitleFont(42);
   fit_sigma32->SetParameter(0,0.536448);
   fit_sigma32->SetParError(0,0);
   fit_sigma32->SetParLimits(0,0,0);
   fit_sigma32->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"62-64% Central");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.67,"k_{fit} = 0.54");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
