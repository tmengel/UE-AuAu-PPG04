#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent12()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:27 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-4.469185,227.8704,25.32538);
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
   
   Double_t g_sigma_cent12_fx1013[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent12_fy1013[8] = { 1, 2.199071, 4.13436, 7.085955, 10.24029, 13.4207, 16.44398, 18.33512 };
   Double_t g_sigma_cent12_fex1013[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent12_fey1013[8] = { 0.000744494, 0.001712503, 0.003556235, 0.007278513, 0.01264244, 0.01962034, 0.02738444, 0.0334817 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent12_fx1013,g_sigma_cent12_fy1013,g_sigma_cent12_fex1013,g_sigma_cent12_fey1013);
   gre->SetName("g_sigma_cent12");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent121013 = new TH1F("Graph_g_sigma_cent121013","Graph",100,0,185.8);
   Graph_g_sigma_cent121013->SetMinimum(0);
   Graph_g_sigma_cent121013->SetMaximum(23.83565);
   Graph_g_sigma_cent121013->SetDirectory(nullptr);
   Graph_g_sigma_cent121013->SetStats(0);
   Graph_g_sigma_cent121013->SetLineWidth(2);
   Graph_g_sigma_cent121013->SetMarkerStyle(20);
   Graph_g_sigma_cent121013->SetMarkerSize(1.2);
   Graph_g_sigma_cent121013->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent121013->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent121013->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent121013->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent121013->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent121013->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent121013->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent121013->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent121013->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent121013->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent121013->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent121013->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent121013->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent121013->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent121013->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent121013->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent121013->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent121013->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent121013->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent121013->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent121013);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma13 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma13->SetFillColor(19);
   fit_sigma13->SetFillStyle(0);
   fit_sigma13->SetMarkerStyle(20);
   fit_sigma13->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma13->SetLineColor(ci);
   fit_sigma13->SetLineStyle(2);
   fit_sigma13->SetLineWidth(2);
   fit_sigma13->GetXaxis()->SetLabelFont(42);
   fit_sigma13->GetXaxis()->SetLabelSize(0.05);
   fit_sigma13->GetXaxis()->SetTitleSize(0.05);
   fit_sigma13->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma13->GetXaxis()->SetTitleFont(42);
   fit_sigma13->GetYaxis()->SetLabelFont(42);
   fit_sigma13->GetYaxis()->SetLabelSize(0.05);
   fit_sigma13->GetYaxis()->SetTitleSize(0.05);
   fit_sigma13->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma13->GetYaxis()->SetTitleFont(42);
   fit_sigma13->SetParameter(0,0.5737209);
   fit_sigma13->SetParError(0,0);
   fit_sigma13->SetParLimits(0,0,0);
   fit_sigma13->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"24-26% Central");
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
