#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent24()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:28 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-3.931586,227.8704,22.27898);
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
   
   Double_t g_sigma_cent24_fx1025[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent24_fy1025[8] = { 1, 2.163909, 3.990183, 6.668621, 9.418184, 12.10294, 14.58863, 16.12958 };
   Double_t g_sigma_cent24_fex1025[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent24_fey1025[8] = { 0.001032014, 0.002317119, 0.004549337, 0.008474529, 0.01355272, 0.01979649, 0.02657194, 0.03185487 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent24_fx1025,g_sigma_cent24_fy1025,g_sigma_cent24_fex1025,g_sigma_cent24_fey1025);
   gre->SetName("g_sigma_cent24");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent241025 = new TH1F("Graph_g_sigma_cent241025","Graph",100,0,185.8);
   Graph_g_sigma_cent241025->SetMinimum(0);
   Graph_g_sigma_cent241025->SetMaximum(20.96846);
   Graph_g_sigma_cent241025->SetDirectory(nullptr);
   Graph_g_sigma_cent241025->SetStats(0);
   Graph_g_sigma_cent241025->SetLineWidth(2);
   Graph_g_sigma_cent241025->SetMarkerStyle(20);
   Graph_g_sigma_cent241025->SetMarkerSize(1.2);
   Graph_g_sigma_cent241025->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent241025->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent241025->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent241025->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent241025->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent241025->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent241025->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent241025->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent241025->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent241025->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent241025->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent241025->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent241025->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent241025->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent241025->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent241025->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent241025->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent241025->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent241025->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent241025->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent241025);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma25 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma25->SetFillColor(19);
   fit_sigma25->SetFillStyle(0);
   fit_sigma25->SetMarkerStyle(20);
   fit_sigma25->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma25->SetLineColor(ci);
   fit_sigma25->SetLineStyle(2);
   fit_sigma25->SetLineWidth(2);
   fit_sigma25->GetXaxis()->SetLabelFont(42);
   fit_sigma25->GetXaxis()->SetLabelSize(0.05);
   fit_sigma25->GetXaxis()->SetTitleSize(0.05);
   fit_sigma25->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma25->GetXaxis()->SetTitleFont(42);
   fit_sigma25->GetYaxis()->SetLabelFont(42);
   fit_sigma25->GetYaxis()->SetLabelSize(0.05);
   fit_sigma25->GetYaxis()->SetTitleSize(0.05);
   fit_sigma25->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma25->GetYaxis()->SetTitleFont(42);
   fit_sigma25->SetParameter(0,0.5527219);
   fit_sigma25->SetParError(0,0);
   fit_sigma25->SetParLimits(0,0,0);
   fit_sigma25->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"48-50% Central");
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
