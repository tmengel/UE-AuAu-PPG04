#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent6()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:27 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-4.430044,227.8704,25.10358);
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
   
   Double_t g_sigma_cent6_fx1007[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent6_fy1007[8] = { 1, 2.202453, 4.144453, 7.099698, 10.23591, 13.37024, 16.33265, 18.17454 };
   Double_t g_sigma_cent6_fex1007[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent6_fey1007[8] = { 0.0006103064, 0.001406039, 0.002974207, 0.006313938, 0.01131204, 0.01794466, 0.02537565, 0.03134197 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent6_fx1007,g_sigma_cent6_fy1007,g_sigma_cent6_fex1007,g_sigma_cent6_fey1007);
   gre->SetName("g_sigma_cent6");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent61007 = new TH1F("Graph_g_sigma_cent61007","Graph",100,0,185.8);
   Graph_g_sigma_cent61007->SetMinimum(0);
   Graph_g_sigma_cent61007->SetMaximum(23.6269);
   Graph_g_sigma_cent61007->SetDirectory(nullptr);
   Graph_g_sigma_cent61007->SetStats(0);
   Graph_g_sigma_cent61007->SetLineWidth(2);
   Graph_g_sigma_cent61007->SetMarkerStyle(20);
   Graph_g_sigma_cent61007->SetMarkerSize(1.2);
   Graph_g_sigma_cent61007->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent61007->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent61007->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent61007->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent61007->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent61007->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent61007->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent61007->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent61007->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent61007->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent61007->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent61007->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent61007->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent61007->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent61007->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent61007->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent61007->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent61007->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent61007->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent61007->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent61007);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma7 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma7->SetFillColor(19);
   fit_sigma7->SetFillStyle(0);
   fit_sigma7->SetMarkerStyle(20);
   fit_sigma7->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma7->SetLineColor(ci);
   fit_sigma7->SetLineStyle(2);
   fit_sigma7->SetLineWidth(2);
   fit_sigma7->GetXaxis()->SetLabelFont(42);
   fit_sigma7->GetXaxis()->SetLabelSize(0.05);
   fit_sigma7->GetXaxis()->SetTitleSize(0.05);
   fit_sigma7->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma7->GetXaxis()->SetTitleFont(42);
   fit_sigma7->GetYaxis()->SetLabelFont(42);
   fit_sigma7->GetYaxis()->SetLabelSize(0.05);
   fit_sigma7->GetYaxis()->SetTitleSize(0.05);
   fit_sigma7->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma7->GetYaxis()->SetTitleFont(42);
   fit_sigma7->SetParameter(0,0.5734963);
   fit_sigma7->SetParError(0,0);
   fit_sigma7->SetParLimits(0,0,0);
   fit_sigma7->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"12-14% Central");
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
