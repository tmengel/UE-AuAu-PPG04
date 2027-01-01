#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent18()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:28 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-4.238479,227.8704,24.01805);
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
   
   Double_t g_sigma_cent18_fx1019[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent18_fy1019[8] = { 1, 2.184788, 4.075972, 6.917676, 9.904581, 12.8733, 15.65861, 17.38863 };
   Double_t g_sigma_cent18_fex1019[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent18_fey1019[8] = { 0.0008936704, 0.002028449, 0.004090031, 0.007992334, 0.01335416, 0.02015024, 0.02762161, 0.03340238 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent18_fx1019,g_sigma_cent18_fy1019,g_sigma_cent18_fex1019,g_sigma_cent18_fey1019);
   gre->SetName("g_sigma_cent18");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent181019 = new TH1F("Graph_g_sigma_cent181019","Graph",100,0,185.8);
   Graph_g_sigma_cent181019->SetMinimum(0);
   Graph_g_sigma_cent181019->SetMaximum(22.60522);
   Graph_g_sigma_cent181019->SetDirectory(nullptr);
   Graph_g_sigma_cent181019->SetStats(0);
   Graph_g_sigma_cent181019->SetLineWidth(2);
   Graph_g_sigma_cent181019->SetMarkerStyle(20);
   Graph_g_sigma_cent181019->SetMarkerSize(1.2);
   Graph_g_sigma_cent181019->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent181019->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent181019->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent181019->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent181019->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent181019->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent181019->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent181019->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent181019->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent181019->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent181019->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent181019->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent181019->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent181019->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent181019->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent181019->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent181019->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent181019->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent181019->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent181019->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent181019);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma19 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma19->SetFillColor(19);
   fit_sigma19->SetFillStyle(0);
   fit_sigma19->SetMarkerStyle(20);
   fit_sigma19->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma19->SetLineColor(ci);
   fit_sigma19->SetLineStyle(2);
   fit_sigma19->SetLineWidth(2);
   fit_sigma19->GetXaxis()->SetLabelFont(42);
   fit_sigma19->GetXaxis()->SetLabelSize(0.05);
   fit_sigma19->GetXaxis()->SetTitleSize(0.05);
   fit_sigma19->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma19->GetXaxis()->SetTitleFont(42);
   fit_sigma19->GetYaxis()->SetLabelFont(42);
   fit_sigma19->GetYaxis()->SetLabelSize(0.05);
   fit_sigma19->GetYaxis()->SetTitleSize(0.05);
   fit_sigma19->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma19->GetYaxis()->SetTitleFont(42);
   fit_sigma19->SetParameter(0,0.5653828);
   fit_sigma19->SetParError(0,0);
   fit_sigma19->SetParLimits(0,0,0);
   fit_sigma19->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"36-38% Central");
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
