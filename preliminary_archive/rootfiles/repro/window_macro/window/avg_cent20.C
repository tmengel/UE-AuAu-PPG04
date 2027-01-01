#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent20()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:30 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-7.491976,227.8704,42.45453);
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
   
   Double_t g_avg_et_cent20_fx1061[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent20_fy1061[8] = { 0.1881438, 0.7428727, 2.212506, 5.494724, 10.20957, 16.35588, 23.98496, 30.73631 };
   Double_t g_avg_et_cent20_fex1061[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent20_fey1061[8] = { 0.000226658, 0.0009035573, 0.002713559, 0.00682043, 0.01280593, 0.02073473, 0.03058638, 0.03953767 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent20_fx1061,g_avg_et_cent20_fy1061,g_avg_et_cent20_fex1061,g_avg_et_cent20_fey1061);
   gre->SetName("g_avg_et_cent20");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent201061 = new TH1F("Graph_g_avg_et_cent201061","Graph",100,0,185.8);
   Graph_g_avg_et_cent201061->SetMinimum(0);
   Graph_g_avg_et_cent201061->SetMaximum(39.9572);
   Graph_g_avg_et_cent201061->SetDirectory(nullptr);
   Graph_g_avg_et_cent201061->SetStats(0);
   Graph_g_avg_et_cent201061->SetLineWidth(2);
   Graph_g_avg_et_cent201061->SetMarkerStyle(20);
   Graph_g_avg_et_cent201061->SetMarkerSize(1.2);
   Graph_g_avg_et_cent201061->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent201061->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent201061->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent201061->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent201061->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent201061->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent201061->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent201061->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent201061->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent201061->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent201061->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent201061->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent201061->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent201061->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent201061->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent201061->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent201061->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent201061->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent201061->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent201061->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent201061);
   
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
      tex = new TLatex(0.19,0.75,"40-42%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
