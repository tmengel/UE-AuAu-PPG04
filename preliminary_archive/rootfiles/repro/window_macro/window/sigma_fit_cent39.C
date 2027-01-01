#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent39()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:29 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-3.3062,227.8704,18.73513);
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
   
   Double_t g_sigma_cent39_fx1040[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent39_fy1040[8] = { 1, 2.085406, 3.726886, 6.026826, 8.298491, 10.45291, 12.38127, 13.5639 };
   Double_t g_sigma_cent39_fex1040[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent39_fey1040[8] = { 0.0009106359, 0.002025096, 0.003901854, 0.007050376, 0.01094, 0.01555705, 0.02059688, 0.0247383 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent39_fx1040,g_sigma_cent39_fy1040,g_sigma_cent39_fex1040,g_sigma_cent39_fey1040);
   gre->SetName("g_sigma_cent39");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent391040 = new TH1F("Graph_g_sigma_cent391040","Graph",100,0,185.8);
   Graph_g_sigma_cent391040->SetMinimum(0);
   Graph_g_sigma_cent391040->SetMaximum(17.63307);
   Graph_g_sigma_cent391040->SetDirectory(nullptr);
   Graph_g_sigma_cent391040->SetStats(0);
   Graph_g_sigma_cent391040->SetLineWidth(2);
   Graph_g_sigma_cent391040->SetMarkerStyle(20);
   Graph_g_sigma_cent391040->SetMarkerSize(1.2);
   Graph_g_sigma_cent391040->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent391040->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent391040->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent391040->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent391040->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent391040->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent391040->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent391040->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent391040->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent391040->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent391040->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent391040->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent391040->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent391040->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent391040->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent391040->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent391040->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent391040->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent391040->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent391040->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent391040);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma40 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma40->SetFillColor(19);
   fit_sigma40->SetFillStyle(0);
   fit_sigma40->SetMarkerStyle(20);
   fit_sigma40->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma40->SetLineColor(ci);
   fit_sigma40->SetLineStyle(2);
   fit_sigma40->SetLineWidth(2);
   fit_sigma40->GetXaxis()->SetLabelFont(42);
   fit_sigma40->GetXaxis()->SetLabelSize(0.05);
   fit_sigma40->GetXaxis()->SetTitleSize(0.05);
   fit_sigma40->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma40->GetXaxis()->SetTitleFont(42);
   fit_sigma40->GetYaxis()->SetLabelFont(42);
   fit_sigma40->GetYaxis()->SetLabelSize(0.05);
   fit_sigma40->GetYaxis()->SetTitleSize(0.05);
   fit_sigma40->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma40->GetYaxis()->SetTitleFont(42);
   fit_sigma40->SetParameter(0,0.5211488);
   fit_sigma40->SetParError(0,0);
   fit_sigma40->SetParLimits(0,0,0);
   fit_sigma40->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"78-80% Central");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.67,"k_{fit} = 0.52");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
