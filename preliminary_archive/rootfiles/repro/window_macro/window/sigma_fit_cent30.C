#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent30()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:29 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-3.633184,227.8704,20.58804);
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
   
   Double_t g_sigma_cent30_fx1031[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent30_fy1031[8] = { 1, 2.135442, 3.888202, 6.400248, 8.922315, 11.34366, 13.54857, 14.90537 };
   Double_t g_sigma_cent30_fex1031[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent30_fey1031[8] = { 0.001100214, 0.002451842, 0.004731419, 0.008531761, 0.01323902, 0.0188743, 0.02493658, 0.02973098 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent30_fx1031,g_sigma_cent30_fy1031,g_sigma_cent30_fex1031,g_sigma_cent30_fey1031);
   gre->SetName("g_sigma_cent30");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent301031 = new TH1F("Graph_g_sigma_cent301031","Graph",100,0,185.8);
   Graph_g_sigma_cent301031->SetMinimum(0);
   Graph_g_sigma_cent301031->SetMaximum(19.37698);
   Graph_g_sigma_cent301031->SetDirectory(nullptr);
   Graph_g_sigma_cent301031->SetStats(0);
   Graph_g_sigma_cent301031->SetLineWidth(2);
   Graph_g_sigma_cent301031->SetMarkerStyle(20);
   Graph_g_sigma_cent301031->SetMarkerSize(1.2);
   Graph_g_sigma_cent301031->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent301031->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent301031->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent301031->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent301031->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent301031->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent301031->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent301031->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent301031->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent301031->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent301031->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent301031->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent301031->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent301031->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent301031->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent301031->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent301031->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent301031->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent301031->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent301031->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent301031);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma31 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma31->SetFillColor(19);
   fit_sigma31->SetFillStyle(0);
   fit_sigma31->SetMarkerStyle(20);
   fit_sigma31->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma31->SetLineColor(ci);
   fit_sigma31->SetLineStyle(2);
   fit_sigma31->SetLineWidth(2);
   fit_sigma31->GetXaxis()->SetLabelFont(42);
   fit_sigma31->GetXaxis()->SetLabelSize(0.05);
   fit_sigma31->GetXaxis()->SetTitleSize(0.05);
   fit_sigma31->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma31->GetXaxis()->SetTitleFont(42);
   fit_sigma31->GetYaxis()->SetLabelFont(42);
   fit_sigma31->GetYaxis()->SetLabelSize(0.05);
   fit_sigma31->GetYaxis()->SetTitleSize(0.05);
   fit_sigma31->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma31->GetYaxis()->SetTitleFont(42);
   fit_sigma31->SetParameter(0,0.5388954);
   fit_sigma31->SetParError(0,0);
   fit_sigma31->SetParLimits(0,0,0);
   fit_sigma31->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"60-62% Central");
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
