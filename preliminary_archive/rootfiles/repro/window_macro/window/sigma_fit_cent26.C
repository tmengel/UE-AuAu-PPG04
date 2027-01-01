#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent26()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:28 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-3.822085,227.8704,21.65848);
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
   
   Double_t g_sigma_cent26_fx1027[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent26_fy1027[8] = { 1, 2.154606, 3.956095, 6.577479, 9.245443, 11.82987, 14.20845, 15.68035 };
   Double_t g_sigma_cent26_fex1027[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent26_fey1027[8] = { 0.001063906, 0.002383026, 0.004646785, 0.00854056, 0.013448, 0.01942702, 0.02591682, 0.03096114 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent26_fx1027,g_sigma_cent26_fy1027,g_sigma_cent26_fex1027,g_sigma_cent26_fey1027);
   gre->SetName("g_sigma_cent26");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent261027 = new TH1F("Graph_g_sigma_cent261027","Graph",100,0,185.8);
   Graph_g_sigma_cent261027->SetMinimum(0);
   Graph_g_sigma_cent261027->SetMaximum(20.38445);
   Graph_g_sigma_cent261027->SetDirectory(nullptr);
   Graph_g_sigma_cent261027->SetStats(0);
   Graph_g_sigma_cent261027->SetLineWidth(2);
   Graph_g_sigma_cent261027->SetMarkerStyle(20);
   Graph_g_sigma_cent261027->SetMarkerSize(1.2);
   Graph_g_sigma_cent261027->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent261027->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent261027->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent261027->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent261027->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent261027->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent261027->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent261027->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent261027->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent261027->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent261027->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent261027->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent261027->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent261027->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent261027->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent261027->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent261027->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent261027->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent261027->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent261027->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent261027);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma27 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma27->SetFillColor(19);
   fit_sigma27->SetFillStyle(0);
   fit_sigma27->SetMarkerStyle(20);
   fit_sigma27->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma27->SetLineColor(ci);
   fit_sigma27->SetLineStyle(2);
   fit_sigma27->SetLineWidth(2);
   fit_sigma27->GetXaxis()->SetLabelFont(42);
   fit_sigma27->GetXaxis()->SetLabelSize(0.05);
   fit_sigma27->GetXaxis()->SetTitleSize(0.05);
   fit_sigma27->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma27->GetXaxis()->SetTitleFont(42);
   fit_sigma27->GetYaxis()->SetLabelFont(42);
   fit_sigma27->GetYaxis()->SetLabelSize(0.05);
   fit_sigma27->GetYaxis()->SetTitleSize(0.05);
   fit_sigma27->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma27->GetYaxis()->SetTitleFont(42);
   fit_sigma27->SetParameter(0,0.5478911);
   fit_sigma27->SetParError(0,0);
   fit_sigma27->SetParLimits(0,0,0);
   fit_sigma27->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"52-54% Central");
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
