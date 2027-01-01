#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent36()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:29 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-3.386126,227.8704,19.18805);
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
   
   Double_t g_sigma_cent36_fx1037[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent36_fy1037[8] = { 1, 2.101526, 3.77768, 6.140642, 8.48157, 10.69968, 12.68525, 13.8918 };
   Double_t g_sigma_cent36_fex1037[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent36_fey1037[8] = { 0.001033653, 0.002297343, 0.004415536, 0.007906812, 0.01211164, 0.01702144, 0.02227573, 0.02648396 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent36_fx1037,g_sigma_cent36_fy1037,g_sigma_cent36_fex1037,g_sigma_cent36_fey1037);
   gre->SetName("g_sigma_cent36");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent361037 = new TH1F("Graph_g_sigma_cent361037","Graph",100,0,185.8);
   Graph_g_sigma_cent361037->SetMinimum(0);
   Graph_g_sigma_cent361037->SetMaximum(18.05934);
   Graph_g_sigma_cent361037->SetDirectory(nullptr);
   Graph_g_sigma_cent361037->SetStats(0);
   Graph_g_sigma_cent361037->SetLineWidth(2);
   Graph_g_sigma_cent361037->SetMarkerStyle(20);
   Graph_g_sigma_cent361037->SetMarkerSize(1.2);
   Graph_g_sigma_cent361037->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent361037->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent361037->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent361037->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent361037->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent361037->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent361037->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent361037->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent361037->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent361037->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent361037->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent361037->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent361037->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent361037->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent361037->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent361037->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent361037->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent361037->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent361037->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent361037->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent361037);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma37 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma37->SetFillColor(19);
   fit_sigma37->SetFillStyle(0);
   fit_sigma37->SetMarkerStyle(20);
   fit_sigma37->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma37->SetLineColor(ci);
   fit_sigma37->SetLineStyle(2);
   fit_sigma37->SetLineWidth(2);
   fit_sigma37->GetXaxis()->SetLabelFont(42);
   fit_sigma37->GetXaxis()->SetLabelSize(0.05);
   fit_sigma37->GetXaxis()->SetTitleSize(0.05);
   fit_sigma37->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma37->GetXaxis()->SetTitleFont(42);
   fit_sigma37->GetYaxis()->SetLabelFont(42);
   fit_sigma37->GetYaxis()->SetLabelSize(0.05);
   fit_sigma37->GetYaxis()->SetTitleSize(0.05);
   fit_sigma37->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma37->GetYaxis()->SetTitleFont(42);
   fit_sigma37->SetParameter(0,0.5259938);
   fit_sigma37->SetParError(0,0);
   fit_sigma37->SetParLimits(0,0,0);
   fit_sigma37->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"72-74% Central");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.67,"k_{fit} = 0.53");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
