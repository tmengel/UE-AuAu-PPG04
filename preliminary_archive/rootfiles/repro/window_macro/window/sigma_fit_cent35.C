#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent35()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:29 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-3.423797,227.8704,19.40152);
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
   
   Double_t g_sigma_cent35_fx1036[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent35_fy1036[8] = { 1, 2.106355, 3.794457, 6.176599, 8.538619, 10.78466, 12.80724, 14.04635 };
   Double_t g_sigma_cent35_fex1036[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent35_fey1036[8] = { 0.001058598, 0.002346025, 0.004497778, 0.008019357, 0.01229446, 0.0173616, 0.02286088, 0.02723812 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent35_fx1036,g_sigma_cent35_fy1036,g_sigma_cent35_fex1036,g_sigma_cent35_fey1036);
   gre->SetName("g_sigma_cent35");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent351036 = new TH1F("Graph_g_sigma_cent351036","Graph",100,0,185.8);
   Graph_g_sigma_cent351036->SetMinimum(0);
   Graph_g_sigma_cent351036->SetMaximum(18.26025);
   Graph_g_sigma_cent351036->SetDirectory(nullptr);
   Graph_g_sigma_cent351036->SetStats(0);
   Graph_g_sigma_cent351036->SetLineWidth(2);
   Graph_g_sigma_cent351036->SetMarkerStyle(20);
   Graph_g_sigma_cent351036->SetMarkerSize(1.2);
   Graph_g_sigma_cent351036->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent351036->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent351036->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent351036->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent351036->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent351036->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent351036->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent351036->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent351036->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent351036->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent351036->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent351036->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent351036->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent351036->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent351036->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent351036->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent351036->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent351036->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent351036->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent351036->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent351036);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma36 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma36->SetFillColor(19);
   fit_sigma36->SetFillStyle(0);
   fit_sigma36->SetMarkerStyle(20);
   fit_sigma36->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma36->SetLineColor(ci);
   fit_sigma36->SetLineStyle(2);
   fit_sigma36->SetLineWidth(2);
   fit_sigma36->GetXaxis()->SetLabelFont(42);
   fit_sigma36->GetXaxis()->SetLabelSize(0.05);
   fit_sigma36->GetXaxis()->SetTitleSize(0.05);
   fit_sigma36->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma36->GetXaxis()->SetTitleFont(42);
   fit_sigma36->GetYaxis()->SetLabelFont(42);
   fit_sigma36->GetYaxis()->SetLabelSize(0.05);
   fit_sigma36->GetYaxis()->SetTitleSize(0.05);
   fit_sigma36->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma36->GetYaxis()->SetTitleFont(42);
   fit_sigma36->SetParameter(0,0.5278835);
   fit_sigma36->SetParError(0,0);
   fit_sigma36->SetParLimits(0,0,0);
   fit_sigma36->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"70-72% Central");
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
