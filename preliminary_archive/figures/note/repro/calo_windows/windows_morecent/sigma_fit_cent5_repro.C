#ifdef __CLING__
#pragma cling optimize(0)
#endif
void sigma_fit_cent5()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:27 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-4.399773,227.8704,24.93205);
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
   
   Double_t g_sigma_cent5_fx1006[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_sigma_cent5_fy1006[8] = { 1, 2.202164, 4.139908, 7.081246, 10.18908, 13.29344, 16.22732, 18.05035 };
   Double_t g_sigma_cent5_fex1006[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_sigma_cent5_fey1006[8] = { 0.0005944326, 0.001369341, 0.002887425, 0.006111111, 0.01093306, 0.01732482, 0.02454565, 0.03041105 };
   TGraphErrors *gre = new TGraphErrors(8,g_sigma_cent5_fx1006,g_sigma_cent5_fy1006,g_sigma_cent5_fex1006,g_sigma_cent5_fey1006);
   gre->SetName("g_sigma_cent5");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_sigma_cent51006 = new TH1F("Graph_g_sigma_cent51006","Graph",100,0,185.8);
   Graph_g_sigma_cent51006->SetMinimum(0);
   Graph_g_sigma_cent51006->SetMaximum(23.46546);
   Graph_g_sigma_cent51006->SetDirectory(nullptr);
   Graph_g_sigma_cent51006->SetStats(0);
   Graph_g_sigma_cent51006->SetLineWidth(2);
   Graph_g_sigma_cent51006->SetMarkerStyle(20);
   Graph_g_sigma_cent51006->SetMarkerSize(1.2);
   Graph_g_sigma_cent51006->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_sigma_cent51006->GetXaxis()->SetRange(1,101);
   Graph_g_sigma_cent51006->GetXaxis()->SetNdivisions(505);
   Graph_g_sigma_cent51006->GetXaxis()->SetLabelFont(42);
   Graph_g_sigma_cent51006->GetXaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent51006->GetXaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent51006->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent51006->GetXaxis()->SetTitleFont(42);
   Graph_g_sigma_cent51006->GetYaxis()->SetTitle("#bar{#sigma} / #bar{#sigma}^{1x1}");
   Graph_g_sigma_cent51006->GetYaxis()->SetNdivisions(505);
   Graph_g_sigma_cent51006->GetYaxis()->SetLabelFont(42);
   Graph_g_sigma_cent51006->GetYaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent51006->GetYaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent51006->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_sigma_cent51006->GetYaxis()->SetTitleFont(42);
   Graph_g_sigma_cent51006->GetZaxis()->SetLabelFont(42);
   Graph_g_sigma_cent51006->GetZaxis()->SetLabelSize(0.05);
   Graph_g_sigma_cent51006->GetZaxis()->SetTitleSize(0.05);
   Graph_g_sigma_cent51006->GetZaxis()->SetTitleOffset(1);
   Graph_g_sigma_cent51006->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_sigma_cent51006);
   
   gre->Draw("ap");
   
   TF1 *fit_sigma6 = new TF1("fit_sigma","x^[0]",0.5,170, TF1::EAddToList::kDefault);
   fit_sigma6->SetFillColor(19);
   fit_sigma6->SetFillStyle(0);
   fit_sigma6->SetMarkerStyle(20);
   fit_sigma6->SetMarkerSize(1.2);

   Int_t ci;      // for color index setting
   TColor *color; // for color definition with alpha
   ci = TColor::GetColor("#ff0000");
   fit_sigma6->SetLineColor(ci);
   fit_sigma6->SetLineStyle(2);
   fit_sigma6->SetLineWidth(2);
   fit_sigma6->GetXaxis()->SetLabelFont(42);
   fit_sigma6->GetXaxis()->SetLabelSize(0.05);
   fit_sigma6->GetXaxis()->SetTitleSize(0.05);
   fit_sigma6->GetXaxis()->SetTitleOffset(1.4);
   fit_sigma6->GetXaxis()->SetTitleFont(42);
   fit_sigma6->GetYaxis()->SetLabelFont(42);
   fit_sigma6->GetYaxis()->SetLabelSize(0.05);
   fit_sigma6->GetYaxis()->SetTitleSize(0.05);
   fit_sigma6->GetYaxis()->SetTitleOffset(1.4);
   fit_sigma6->GetYaxis()->SetTitleFont(42);
   fit_sigma6->SetParameter(0,0.5725526);
   fit_sigma6->SetParError(0,0);
   fit_sigma6->SetParLimits(0,0,0);
   fit_sigma6->Draw("SAME");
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
      tex = new TLatex(0.19,0.73,"10-12% Central");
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
