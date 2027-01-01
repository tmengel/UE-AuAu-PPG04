#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent9()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:30 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-19.15495,227.8704,108.5447);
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
   
   Double_t g_avg_et_cent9_fx1050[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent9_fy1050[8] = { 0.4785914, 1.892118, 5.640293, 14.0269, 26.08359, 41.81321, 61.32985, 78.58439 };
   Double_t g_avg_et_cent9_fex1050[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent9_fey1050[8] = { 0.0003775872, 0.001504901, 0.004520446, 0.01134506, 0.02130785, 0.03452195, 0.0509491, 0.0658263 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent9_fx1050,g_avg_et_cent9_fy1050,g_avg_et_cent9_fex1050,g_avg_et_cent9_fey1050);
   gre->SetName("g_avg_et_cent9");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent91050 = new TH1F("Graph_g_avg_et_cent91050","Graph",100,0,185.8);
   Graph_g_avg_et_cent91050->SetMinimum(0);
   Graph_g_avg_et_cent91050->SetMaximum(102.1597);
   Graph_g_avg_et_cent91050->SetDirectory(nullptr);
   Graph_g_avg_et_cent91050->SetStats(0);
   Graph_g_avg_et_cent91050->SetLineWidth(2);
   Graph_g_avg_et_cent91050->SetMarkerStyle(20);
   Graph_g_avg_et_cent91050->SetMarkerSize(1.2);
   Graph_g_avg_et_cent91050->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent91050->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent91050->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent91050->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent91050->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent91050->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent91050->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent91050->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent91050->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent91050->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent91050->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent91050->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent91050->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent91050->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent91050->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent91050->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent91050->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent91050->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent91050->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent91050->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent91050);
   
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
      tex = new TLatex(0.19,0.75,"18-20%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
