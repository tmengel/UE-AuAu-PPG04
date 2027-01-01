#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent7()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:30 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-22.34362,227.8704,126.6138);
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
   
   Double_t g_avg_et_cent7_fx1048[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent7_fy1048[8] = { 0.5579253, 2.206082, 6.577454, 16.35885, 30.42476, 48.77821, 71.53893, 91.66612 };
   Double_t g_avg_et_cent7_fex1048[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent7_fey1048[8] = { 0.0004110745, 0.001636797, 0.00492144, 0.01234698, 0.02319998, 0.03757402, 0.05550231, 0.07175949 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent7_fx1048,g_avg_et_cent7_fy1048,g_avg_et_cent7_fex1048,g_avg_et_cent7_fey1048);
   gre->SetName("g_avg_et_cent7");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent71048 = new TH1F("Graph_g_avg_et_cent71048","Graph",100,0,185.8);
   Graph_g_avg_et_cent71048->SetMinimum(0);
   Graph_g_avg_et_cent71048->SetMaximum(119.166);
   Graph_g_avg_et_cent71048->SetDirectory(nullptr);
   Graph_g_avg_et_cent71048->SetStats(0);
   Graph_g_avg_et_cent71048->SetLineWidth(2);
   Graph_g_avg_et_cent71048->SetMarkerStyle(20);
   Graph_g_avg_et_cent71048->SetMarkerSize(1.2);
   Graph_g_avg_et_cent71048->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent71048->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent71048->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent71048->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent71048->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent71048->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent71048->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent71048->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent71048->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent71048->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent71048->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent71048->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent71048->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent71048->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent71048->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent71048->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent71048->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent71048->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent71048->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent71048->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent71048);
   
   gre->Draw("ap");
   TLatex *   tex = new TLatex(0.19,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.75,"14-16%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
