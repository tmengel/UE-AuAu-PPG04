#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent15()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:27 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-4.384754,227.8704,24.84694);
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
   
   Double_t g_sigma_cent15_fx1016[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent15_fy1016[8] = { 1, 2.193201, 4.11095, 7.02022, 10.11081, 13.21351, 16.1492, 17.98874 };
   Double_t g_sigma_cent15_fex1016[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent15_fey1016[8] = { 0.0008191947, 0.001869507, 0.003822317, 0.007643885, 0.01305621, 0.02001496, 0.02766726, 0.03368512 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent15_fx1016,g_sigma_cent15_fy1016,g_sigma_cent15_fex1016,g_sigma_cent15_fey1016);
   gre->SetName("g_sigma_cent15");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent151016 = new TH1F("Graph_g_sigma_cent151016","Graph",100,0,185.8);
   Graph_g_sigma_cent151016->SetMinimum(0);
   Graph_g_sigma_cent151016->SetMaximum(23.38536);
   Graph_g_sigma_cent151016->SetDirectory(nullptr);
   Graph_g_sigma_cent151016->SetStats(0);
   Graph_g_sigma_cent151016->SetLineWidth(2);
   Graph_g_sigma_cent151016->SetMarkerStyle(20);
   Graph_g_sigma_cent151016->SetMarkerSize(1.2);
   Graph_g_sigma_cent151016->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent151016->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent151016->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent151016->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent151016->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent151016->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent151016->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent151016->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent151016->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent151016->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent151016->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent151016->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent151016->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent151016->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent151016->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent151016->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent151016->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent151016->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent151016->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent151016->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent151016);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma16 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma16->SetFillColor(19);
   fit_sigma16->SetFillStyle(0);
   fit_sigma16->SetMarkerStyle(20);
   fit_sigma16->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma16->SetLineColor(ci);
   fit_sigma16->SetLineStyle(2);
   fit_sigma16->SetLineWidth(2);
   fit_sigma16->GetXaxis()->SetLabelFont(42);
   fit_sigma16->GetXaxis()->SetLabelSize(0.05);
   fit_sigma16->GetXaxis()->SetTitleSize(0.05);
   fit_sigma16->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma16->GetXaxis()->SetTitleFont(42);
   fit_sigma16->GetYaxis()->SetLabelFont(42);
   fit_sigma16->GetYaxis()->SetLabelSize(0.05);
   fit_sigma16->GetYaxis()->SetTitleSize(0.05);
   fit_sigma16->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma16->GetYaxis()->SetTitleFont(42);
   fit_sigma16->SetParameter(0,0.5706078);
   fit_sigma16->SetParError(0,0);
   fit_sigma16->SetParLimits(0,0,0);
   fit_sigma16->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"30-32% Central");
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
