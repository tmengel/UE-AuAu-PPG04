#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent26()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:31 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-3.984609,227.8704,22.57945);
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
   
   Double_t g_avg_et_cent26_fx1067[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent26_fy1067[8] = { 0.1002501, 0.3956657, 1.177429, 2.923847, 5.429533, 8.697829, 12.75323, 16.34711 };
   Double_t g_avg_et_cent26_fex1067[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent26_fey1067[8] = { 0.0001589145, 0.0006322103, 0.001901898, 0.004780641, 0.008991879, 0.01456692, 0.02148387, 0.02775159 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent26_fx1067,g_avg_et_cent26_fy1067,g_avg_et_cent26_fex1067,g_avg_et_cent26_fey1067);
   gre->SetName("g_avg_et_cent26");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent261067 = new TH1F("Graph_g_avg_et_cent261067","Graph",100,0,185.8);
   Graph_g_avg_et_cent261067->SetMinimum(0);
   Graph_g_avg_et_cent261067->SetMaximum(21.25125);
   Graph_g_avg_et_cent261067->SetDirectory(nullptr);
   Graph_g_avg_et_cent261067->SetStats(0);
   Graph_g_avg_et_cent261067->SetLineWidth(2);
   Graph_g_avg_et_cent261067->SetMarkerStyle(20);
   Graph_g_avg_et_cent261067->SetMarkerSize(1.2);
   Graph_g_avg_et_cent261067->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent261067->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent261067->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent261067->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent261067->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent261067->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent261067->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent261067->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent261067->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent261067->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent261067->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent261067->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent261067->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent261067->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent261067->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent261067->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent261067->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent261067->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent261067->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent261067->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent261067);
   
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
      tex = new TLatex(0.19,0.75,"52-54%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
