#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent27()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:28 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-3.768078,227.8704,21.35244);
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
   
   Double_t g_sigma_cent27_fx1028[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent27_fy1028[8] = { 1, 2.1506, 3.942902, 6.541511, 9.177573, 11.71689, 14.03388, 15.45878 };
   Double_t g_sigma_cent27_fex1028[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent27_fey1028[8] = { 0.001073147, 0.002402737, 0.00467708, 0.00856311, 0.01343533, 0.01929709, 0.02559819, 0.03049082 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent27_fx1028,g_sigma_cent27_fy1028,g_sigma_cent27_fex1028,g_sigma_cent27_fey1028);
   gre->SetName("g_sigma_cent27");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent271028 = new TH1F("Graph_g_sigma_cent271028","Graph",100,0,185.8);
   Graph_g_sigma_cent271028->SetMinimum(0);
   Graph_g_sigma_cent271028->SetMaximum(20.09642);
   Graph_g_sigma_cent271028->SetDirectory(nullptr);
   Graph_g_sigma_cent271028->SetStats(0);
   Graph_g_sigma_cent271028->SetLineWidth(2);
   Graph_g_sigma_cent271028->SetMarkerStyle(20);
   Graph_g_sigma_cent271028->SetMarkerSize(1.2);
   Graph_g_sigma_cent271028->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent271028->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent271028->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent271028->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent271028->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent271028->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent271028->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent271028->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent271028->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent271028->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent271028->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent271028->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent271028->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent271028->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent271028->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent271028->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent271028->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent271028->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent271028->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent271028->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent271028);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma28 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma28->SetFillColor(19);
   fit_sigma28->SetFillStyle(0);
   fit_sigma28->SetMarkerStyle(20);
   fit_sigma28->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma28->SetLineColor(ci);
   fit_sigma28->SetLineStyle(2);
   fit_sigma28->SetLineWidth(2);
   fit_sigma28->GetXaxis()->SetLabelFont(42);
   fit_sigma28->GetXaxis()->SetLabelSize(0.05);
   fit_sigma28->GetXaxis()->SetTitleSize(0.05);
   fit_sigma28->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma28->GetXaxis()->SetTitleFont(42);
   fit_sigma28->GetYaxis()->SetLabelFont(42);
   fit_sigma28->GetYaxis()->SetLabelSize(0.05);
   fit_sigma28->GetYaxis()->SetTitleSize(0.05);
   fit_sigma28->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma28->GetYaxis()->SetTitleFont(42);
   fit_sigma28->SetParameter(0,0.5457526);
   fit_sigma28->SetParError(0,0);
   fit_sigma28->SetParLimits(0,0,0);
   fit_sigma28->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"54-56% Central");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.67,"k_{fit} = 0.55");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
