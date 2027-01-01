#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent2()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:26 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-4.236661,227.8704,24.00775);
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
   
   Double_t g_sigma_cent2_fx1003[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent2_fy1003[8] = { 1, 2.199189, 4.120753, 7.001031, 9.994456, 12.93602, 15.68669, 17.38117 };
   Double_t g_sigma_cent2_fex1003[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent2_fey1003[8] = { 0.0005397404, 0.001242906, 0.002618818, 0.005551475, 0.009925977, 0.01573467, 0.0223627, 0.02786528 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent2_fx1003,g_sigma_cent2_fy1003,g_sigma_cent2_fex1003,g_sigma_cent2_fey1003);
   gre->SetName("g_sigma_cent2");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent21003 = new TH1F("Graph_g_sigma_cent21003","Graph",100,0,185.8);
   Graph_g_sigma_cent21003->SetMinimum(0);
   Graph_g_sigma_cent21003->SetMaximum(22.59553);
   Graph_g_sigma_cent21003->SetDirectory(nullptr);
   Graph_g_sigma_cent21003->SetStats(0);
   Graph_g_sigma_cent21003->SetLineWidth(2);
   Graph_g_sigma_cent21003->SetMarkerStyle(20);
   Graph_g_sigma_cent21003->SetMarkerSize(1.2);
   Graph_g_sigma_cent21003->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent21003->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent21003->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent21003->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent21003->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent21003->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent21003->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent21003->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent21003->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent21003->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent21003->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent21003->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent21003->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent21003->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent21003->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent21003->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent21003->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent21003->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent21003->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent21003->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent21003);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma3 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma3->SetFillColor(19);
   fit_sigma3->SetFillStyle(0);
   fit_sigma3->SetMarkerStyle(20);
   fit_sigma3->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma3->SetLineColor(ci);
   fit_sigma3->SetLineStyle(2);
   fit_sigma3->SetLineWidth(2);
   fit_sigma3->GetXaxis()->SetLabelFont(42);
   fit_sigma3->GetXaxis()->SetLabelSize(0.05);
   fit_sigma3->GetXaxis()->SetTitleSize(0.05);
   fit_sigma3->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma3->GetXaxis()->SetTitleFont(42);
   fit_sigma3->GetYaxis()->SetLabelFont(42);
   fit_sigma3->GetYaxis()->SetLabelSize(0.05);
   fit_sigma3->GetYaxis()->SetTitleSize(0.05);
   fit_sigma3->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma3->GetYaxis()->SetTitleFont(42);
   fit_sigma3->SetParameter(0,0.5680281);
   fit_sigma3->SetParError(0,0);
   fit_sigma3->SetParLimits(0,0,0);
   fit_sigma3->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"4-6% Central");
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
